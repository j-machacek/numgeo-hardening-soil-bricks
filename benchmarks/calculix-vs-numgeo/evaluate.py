"""Compare CalculiX with the UMAT and native numgeo on the 40 element tests of cases.py.

    python evaluate.py                                     # check the archived histories in curves/
    python evaluate.py --ccx <ccx> --numgeo <numgeo>       # run both solvers and compare the new results
    python evaluate.py --ccx <ccx> --numgeo <numgeo> --write   # and replace curves/

Requires numpy. The solvers run in temporary directories, --jobs cases at the same time.

22.12.2026, J. Machacek - Initial version
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import numpy as np

import cases

ROOT = cases.ROOT
COLUMNS = ['exx', 'eyy', 'ezz', 'gxy', 'sxx', 'syy', 'szz', 'sxy', 'pp', 'gammapss']
HEADER = ','.join(['fraction'] + [f'{s}_{k}' for s in ('numgeo', 'ccx') for k in COLUMNS]
                  + ['max_abs_strain_difference', 'max_abs_stress_difference'])
# Largest accepted stress difference in kPa between any CalculiX integration point and numgeo. The strain paths are
# limited by the digits of the output files, the triaxial tests also by the equilibrium iterations.
LIMIT = {False: .01, True: .02}
# and the same for the strains: prescribed on the strain paths, except for the loading direction free in the triaxial tests
LIMIT_STRAIN = {False: 1e-7, True: 1e-6}


def run(command, cwd, log, end):
    env = dict(os.environ, OMP_NUM_THREADS='1')
    with open(cwd / log, 'w') as f:
        code = subprocess.run(command, cwd=cwd, stdout=f, stderr=subprocess.STDOUT, env=env, timeout=900).returncode
    text = (cwd / log).read_text(errors='replace')
    if code or end not in text:
        raise RuntimeError(f'{command}: exit status {code}\n{text[-1500:]}')


def solve_calculix(exe, name, folder):
    shutil.copy(ROOT / 'calculix' / (name + '.inp'), folder)
    run([exe, '-i', name], folder, 'ccx.log', 'Job finished')
    return read_calculix(folder / (name + '.dat'))


def read_calculix(file):
    """Load fraction, stresses and strains (xx, yy, zz, xy) and state variables 3 and 2 of all points."""
    blocks = {}
    pattern = r' (stresses|strains|internal state variables) \(.*?time\s+(\S+)\n\n(.*?)\n(?=\n|\Z)'
    for kind, time, block in re.findall(pattern, file.read_text() + '\n', re.S):
        rows = np.array([line.split() for line in block.strip().splitlines()], dtype=float)
        if rows.shape[0] != 16 or not np.isfinite(rows).all():
            raise ValueError(f'{file}: incomplete output at {time}')
        blocks.setdefault(kind, []).append((float(time), rows[:, 2:]))
    t = np.array([x[0] for x in blocks['stresses']])
    stress = np.array([x[1][:, :4] for x in blocks['stresses']])
    strain = np.array([x[1][:, :4] for x in blocks['strains']])*[1, 1, 1, 2]
    state = np.array([x[1][:, [2, 1]] for x in blocks['internal state variables']])
    return t, stress, strain, state


def solve_numgeo(exe, name, folder):
    shutil.copy(ROOT / 'numgeo' / (name + '.inp'), folder)
    run([exe, 'inp=' + name, 'out=' + name, 'ncpus=1'], folder, 'console.log', '')
    if 'NUMGEO *END*' not in (folder / (name + '.log')).read_text(errors='replace'):
        raise RuntimeError(name + ': numgeo did not finish')
    file = folder / (name + '-print-out') / 'SOIL_ip_1.dat'
    fields = file.read_text().splitlines()[1].split()
    raw = np.loadtxt(file, skiprows=2, ndmin=2)
    keys = ['STRESS11', 'STRESS22', 'STRESS33', 'STRESS12', 'STRAIN11', 'STRAIN22', 'STRAIN33', 'STRAIN12',
            'STRESS-PRECON', 'STRAIN-DEV-PL']
    points = raw[:, 1:].reshape(len(raw), 8, -1)[:, :, [fields.index(k)-1 for k in keys]]
    if np.ptp(points[:, :, :4], axis=1).max() > 1e-3*abs(points[:, :, :4]).max():
        raise ValueError(name + ': numgeo specimen is not homogeneous')
    return raw[:, 0], points[:, 0]


def compute(name, ccx, numgeo):
    d = cases.definition(name)
    with tempfile.TemporaryDirectory() as tmp:
        t, stress, strain, state = solve_calculix(ccx, name, Path(tmp))
    with tempfile.TemporaryDirectory() as tmp:
        t_ng, ng = solve_numgeo(numgeo, name, Path(tmp))
    # Both solvers use fixed increments. Compare the states with the same load fraction.
    index = {round(x, 6): i for i, x in enumerate(t)}
    pairs = [(index[round(x, 6)], i) for i, x in enumerate(t_ng) if round(x, 6) in index]
    if len(pairs) != cases.INCREMENTS:
        raise ValueError(f'{name}: {len(pairs)} common states instead of {cases.INCREMENTS}')
    a, b = np.array(pairs).T
    ng = ng[b]
    differences = [abs(ccx_values[a] - ng[:, None, i]).max(axis=(1, 2))
                   for ccx_values, i in ((strain, slice(4, 8)), (stress, slice(0, 4)))]
    rows = np.column_stack([t[a], ng[:, 4:8], ng[:, :4], ng[:, 8:],
                            strain[a].mean(1), stress[a].mean(1), state[a].mean(1), *differences])
    start = [0] + ([0]*4 + d['stress'] + [0, np.nan, np.nan])*2 + [0, 0]
    return np.vstack([start, rows])


def check(name, rows):
    """Largest stress difference (kPa), relative to the largest stress of the test, relative differences of pp and gammapss,
    largest strain difference."""
    d = cases.definition(name)
    if rows.shape != (cases.INCREMENTS + 1, HEADER.count(',') + 1) or not np.isfinite(rows[1:]).all():
        raise ValueError(name + ': incomplete history')
    ng, cc = rows[1:, 5:11], rows[1:, 15:21]
    # The archived mean of the points can never deviate more than the largest difference of a point
    if (abs(ng[:, :4]-cc[:, :4]).max(1) > rows[1:, -1] + 1e-6).any() or \
            (abs(rows[1:, 1:5]-rows[1:, 11:15]).max(1) > rows[1:, -2] + 1e-9).any():
        raise ValueError(name + ': inconsistent history')
    worst, strain = rows[:, -1].max(), rows[:, -2].max()
    scale = abs(ng[:, :4]).max()
    state = [abs(ng[:, i]-cc[:, i]).max()/max(abs(ng[:, i]).max(), 1e-12) for i in (4, 5)]
    return worst, worst/scale, *state, strain, worst <= LIMIT[d['triaxial']] and strain <= LIMIT_STRAIN[d['triaxial']]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--ccx', type=Path, help='CalculiX executable linked with ccx_umat.f90')
    parser.add_argument('--numgeo', type=Path, help='numgeo executable')
    parser.add_argument('--write', action='store_true', help='replace the archived histories by the new results')
    parser.add_argument('--jobs', type=int, default=8)
    parser.add_argument('names', nargs='*', help='cases, default: all')
    args = parser.parse_args()
    if bool(args.ccx) != bool(args.numgeo):
        parser.error('--ccx and --numgeo are needed together')
    names = args.names or list(cases.all_cases())

    def one(name):
        file = ROOT / 'curves' / (name + '.csv')
        if not args.ccx:
            return name, np.genfromtxt(file, delimiter=',', skip_header=1)
        try:
            rows = compute(name, args.ccx.resolve(strict=True), args.numgeo.resolve(strict=True))
        except Exception as error:
            return name, error
        if args.write:
            file.parent.mkdir(exist_ok=True)
            np.savetxt(file, rows, delimiter=',', header=HEADER, comments='', fmt='%.8g')
        return name, rows

    with ThreadPoolExecutor(args.jobs) as pool:
        results = list(pool.map(one, names))
    failed, worst = [], []
    print(f'{"case":18s} {"max |dS| kPa":>13s} {"relative":>10s} {"pp rel.":>10s} {"gammapss rel.":>14s} {"max |dE|":>10s}')
    for name, rows in results:
        if isinstance(rows, Exception):
            failed.append(name)
            print(f'{name:18s} FAILED {rows}')
            continue
        difference, relative, pp, gamma, strain, ok = check(name, rows)
        worst.append((difference, relative, name, strain))
        print(f'{name:18s} {difference:13.6f} {relative:10.2e} {pp:10.2e} {gamma:14.2e} {strain:10.2e}{"" if ok else "   ABOVE LIMIT"}')
        if not ok:
            failed.append(name)
    if worst:
        print(f'\n{len(worst)} cases, largest difference {max(worst)[0]:.6f} kPa ({max(worst)[2]}), '
              f'largest relative difference {max(x[1] for x in worst):.2e} ({max(worst, key=lambda x: x[1])[2]}), '
              f'largest strain difference {max(x[3] for x in worst):.2e}')
    raise SystemExit(f'{len(failed)} cases failed: ' + ', '.join(failed) if failed else 0)


if __name__ == '__main__':
    main()
