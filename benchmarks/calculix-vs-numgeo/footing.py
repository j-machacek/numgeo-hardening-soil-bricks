"""Circular shallow foundation: CalculiX with the UMAT against native numgeo.

Geometry, material and initial state are those of the Abaqus benchmark in examples/umat/circular footing; material and
initial state are read from its input file. Two meshes of axisymmetric 8-node elements:

    fine      2500 elements of 0.2 m, the mesh of the Abaqus benchmark
    coarse    256 elements, 0.2 m at the footing and larger away from it

    python footing.py --mesh fine --write-decks <folder>                       # input files of both solvers
    python footing.py --mesh fine --ccx <ccx> --numgeo <numgeo> [--threads n]  # run and replace curves/footing-fine-*.csv
    python footing.py                                                          # compare the archived results

Requires numpy. Units: m, kN, kPa.

22.12.2026, J. Machacek - Initial version
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from math import gcd
import os
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np

from cases import ROOT, fmt

ABAQUS = ROOT.parents[1] / 'examples/umat/circular footing/circular-footing/input-abaqus.inp'
PRESSURE = 400.    # kPa on r <= 1 m
STEP = .0125       # largest load increment, fraction of PRESSURE
# Tolerances of the residual forces and of the last displacement correction. CalculiX relates the residual to the mean
# nodal force, numgeo to the forces of the whole model including its weight: numgeo needs the smaller number.
TOLERANCE = {'calculix': '1.e-3, 1.e-2', 'numgeo': '1e-3, 1e-3, 1e-4'}
# Element boundaries: distances from the axis and depths
MESHES = {'coarse': [0, .2, .4, .6, .8, 1, 1.2, 1.4, 1.6, 2, 2.4, 3, 4, 5, 6.4, 8, 10],
          'fine': [i/5 for i in range(51)]}
DEPTH = 10.
# Largest accepted difference in mm: footing centre over the whole loading path, surface at the end. The surface next to
# the footing edge (distances from the axis) is only reported: the cohesionless soil fails there without confinement, and
# its heave depends on the tolerances above also within one solver. This zone is larger in the fine mesh.
LIMIT = .1
EDGE = {'coarse': (.85, 1.45), 'fine': (.75, 1.85)}


def mesh(name):
    def with_midpoints(a):
        return sorted(a + [(p+q)/2 for p, q in zip(a, a[1:])])

    boundaries = MESHES[name]
    r, y = with_midpoints(boundaries), with_midpoints([DEPTH-z for z in boundaries])
    number, nodes = {}, {}
    for i in range(len(r)):
        for j in range(len(y)):
            if not (i % 2 and j % 2):
                number[i, j] = len(number)+1
                nodes[number[i, j]] = (r[i], y[j])
    cells = [[number[i+a, j+b] for a, b in ((0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1))]
             for i in range(0, len(r)-1, 2) for j in range(0, len(y)-1, 2)]
    # CalculiX gives every thread a block of consecutive elements. Neighbouring elements get distant numbers, so that
    # the expensive elements at the footing are shared by all threads.
    n = len(cells)
    stride = next(k for k in range(int(.618*n), n) if gcd(k, n) == 1)
    return nodes, {i+1: cells[i*stride % n] for i in range(n)}


@lru_cache
def model(name):
    text = ABAQUS.read_text()
    material = re.search(r'^\*User Material[^\n]*\n(.*?)(?=^\*(?!\*))', text, re.S | re.M | re.I)[1]
    props = [float(x.lower().replace('d', 'e')) for line in material.splitlines() if not line.startswith('**')
             for x in line.split(',')]
    density = float(re.search(r'^\*Density\s*\n([^,\n]+)', text, re.M | re.I)[1])
    stress = re.search(r'type=stress, geostatic\s*\n[^,]+,(.*)', text, re.I)[1]
    s1, y1, s2, y2, k0, _ = [float(x) for x in stress.split(',')]
    assert len(props) == 16
    return *mesh(name), props, density, lambda y: s1 + (s2-s1)*(y-y1)/(y2-y1), k0


def node_sets(nodes):
    tol = 1e-6
    r = {n: x for n, (x, y) in nodes.items()}
    top = sorted((n for n, (x, y) in nodes.items() if abs(y-DEPTH) < tol), key=r.get)
    return {'axis': [n for n, (x, y) in nodes.items() if abs(x) < tol],
            'outer': [n for n, (x, y) in nodes.items() if abs(x-10) < tol],
            'bottom': [n for n, (x, y) in nodes.items() if abs(y) < tol],
            'top': top, 'pad': [n for n in top if r[n] < 1+tol]}


def lines(items, per_line=8):
    items = [str(i) for i in items]
    return ''.join(', '.join(items[i:i+per_line]) + '\n' for i in range(0, len(items), per_line))


def points(nodes, connectivity):
    """Vertical coordinates of the 3 x 3 Gauss points, first local direction first."""
    g = .6**.5
    xy = np.array([nodes[n] for n in connectivity])
    y = []
    for eta in (-g, 0, g):
        for xi in (-g, 0, g):
            corner = [(1+a*xi)*(1+b*eta)*(a*xi+b*eta-1)/4 for a, b in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
            middle = [(1-xi**2)*(1-eta)/2, (1+xi)*(1-eta**2)/2, (1-xi**2)*(1+eta)/2, (1-xi)*(1-eta**2)/2]
            y.append(np.dot(corner + middle, xy[:, 1]))
    return y


def loaded_faces(elements, pad):
    """Elements below the footing and the CalculiX number of their loaded edge."""
    pad = set(pad)
    return [(e, i+1) for e, c in elements.items() for i in range(4) if {c[i], c[(i+1) % 4], c[i+4]} <= pad]


def calculix(name, tangent):
    nodes, elements, props, density, sigma_v, k0 = model(name)
    sets = node_sets(nodes)
    s = '*Heading\nnumgeo-hardening-soil-bricks | Circular shallow foundation\n*Node, nset=ALL\n'
    s += ''.join(f'{n}, {x:.12g}, {y:.12g}, 0.\n' for n, (x, y) in nodes.items())
    s += '*Element, type=CAX8, elset=SOIL\n' + ''.join(f'{e}, ' + lines(c) for e, c in elements.items())
    s += ''.join(f'*Nset, nset={k.upper()}\n' + lines(v) for k, v in sets.items())
    s += '*Solid Section, elset=SOIL, material=ABAQUSHARDENING-SOIL-MN-BRICKS\n'
    s += f'*Material, name=ABAQUSHARDENING-SOIL-MN-BRICKS\n*Density\n{density}\n*Depvar\n73\n*User Material, constants=17\n'
    s += fmt(props + [tangent, 0])
    # CalculiX expands CAX8 to C3D20 (3 layers of the 9 points): stresses at 27 points
    s += '*Initial Conditions, type=STRESS\n'
    for e, c in elements.items():
        for i, y in enumerate(points(nodes, c)*3, 1):
            v = sigma_v(y)
            s += f'{e}, {i}, {k0*v:.9g}, {v:.9g}, {k0*v:.9g}, 0, 0, 0\n'
    s += '*Boundary\nAXIS, 1, 1\nOUTER, 1, 1\nBOTTOM, 1, 2\n'
    gravity = 'SOIL, GRAV, 10., 0., -1., 0.\n'
    output = '*Node Print, nset=TOP, frequency=1\nU\n'
    s += f'*Amplitude, name=HOLD\n0, 1\n1, 1\n*Step\n*Static\n1., 1.\n*Dload, amplitude=HOLD\n{gravity}{output}*End Step\n'
    s += f'*Step, inc=100000\n*Static\n{STEP}, 1., 1.e-6, {STEP}\n'
    # The elastic operator converges linearly: allow 1000 iterations, never use the alternative tolerance of 2 %
    s += '*Controls, parameters=TIME INCREMENTATION\n1000, 1000, 1000, 1000, 1000, 4, , 10\n'
    s += f'*Controls, parameters=FIELD\n{TOLERANCE["calculix"]}\n*Dload\n'
    s += ''.join(f'{e}, P{face}, {PRESSURE}\n' for e, face in loaded_faces(elements, sets['pad']))
    return s + output + '*End Step\n'


def numgeo(name, tangent):
    nodes, elements, props, density, sigma_v, k0 = model(name)
    sets = node_sets(nodes)
    s = '** numgeo-hardening-soil-bricks | Circular shallow foundation\n*Node\n'
    s += ''.join(f'{n}, {x:.12g}, {y:.12g}\n' for n, (x, y) in nodes.items())
    s += '*Element, type=u8-solid-ax\n' + ''.join(f'{e}, ' + lines(c) for e, c in elements.items())
    s += '*Elset, elset=soil\n' + lines(elements)
    s += ''.join(f'*Nset, nset={k}\n' + lines(v) for k, v in sets.items())
    s += '*Surface, type=node, name=surface\npad\n'
    s += '*Material, name=soil, phases=1\n*Mechanical=Hardening-Soil-MN-Bricks\n' + fmt(props)
    s += f'*Optional mechanical parameter\ntangent, {tangent}\n*Density\n{density}\n*Assign material, elset=soil, material=soil\n'
    s += f'*Initial conditions, type=stress, geostatic\nsoil, {DEPTH}, {sigma_v(DEPTH):g}, 0, {sigma_v(0):g}, {k0}, {k0}\n'
    s += '*Amplitude, name=ramp, type=ramp\n0, 0, 1, 1\n'
    fixed = '*Body force, instant\nsoil, GRAV, 10, 0, -1, 0\n*Boundary\naxis, u1, 0\nouter, u1, 0\nbottom, u1, 0\nbottom, u2, 0\n'
    s += f'*Step, name=gravity, inc=1\n*Geostatic\n{fixed}*End step\n'
    s += f'*Step, name=loading, inc=100000, maxiter=400\n*Static\n{STEP}, 1, 1e-6, {STEP}\n'
    s += f'*Controls, u, modify\n{TOLERANCE["numgeo"]}, 1e-9, 1e-12, 1.\n{fixed}'
    s += f'*DSload, amplitude=ramp\nsurface, p, {-PRESSURE}\n'
    s += '*Output, print\n*Frequency=1\n*Node output, nset=top\nU\n'
    s += f'*Output, field, vtk, ascii\n*Frequency={round(1/STEP)}\n*Element output, elset=soil\nS\n'
    return s + '*End step\n*End input\n'


def run(command, cwd, threads):
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    with open(cwd / 'console.log', 'w') as f:
        code = subprocess.run(command, cwd=cwd, env=env, stdout=f, stderr=subprocess.STDOUT).returncode
    log = (cwd / 'console.log').read_text(errors='replace')
    if code:
        raise RuntimeError(f'{command}: exit status {code}\n{log[-1500:]}')
    return log


def top_nodes(name):
    nodes = model(name)[0]
    return node_sets(nodes)['top'], nodes


def read_calculix(name, folder):
    """Settlement in mm of the top nodes (columns) for every pressure (first column)."""
    top, _ = top_nodes(name)
    rows = []
    for t, block in re.findall(r'displacements .*?for set TOP and time\s+(\S+)\n\n(.*?)\n(?=\n|\Z)',
                               (folder / 'footing.dat').read_text() + '\n', re.S):
        u = {int(r.split()[0]): float(r.split()[2]) for r in block.splitlines()}
        rows.append([PRESSURE*(float(t)-1)] + [-1000*u[n] for n in top])
    return np.array(rows)


def read_numgeo(name, folder):
    top, _ = top_nodes(name)
    columns = []
    for n in top:
        raw = np.loadtxt(folder / 'footing-print-out' / f'TOP_node_{n}.dat', skiprows=1)
        columns.append(-1000*raw[:, 2])
    rows = np.column_stack([PRESSURE*(raw[:, 0]-1)] + columns)
    return np.vstack([np.zeros(rows.shape[1]), rows])  # the output starts with the first load increment


def solve(name, solver, exe, threads, tangent, keep):
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(keep or tmp) / solver
        folder.mkdir(parents=True, exist_ok=True)
        (folder / 'footing.inp').write_text({'calculix': calculix, 'numgeo': numgeo}[solver](name, tangent), newline='\n')
        if solver == 'calculix':
            log = run([exe, '-i', 'footing'], folder, threads)
            if 'Job finished' not in log:
                raise RuntimeError(log[-1500:])
            return read_calculix(name, folder)
        run([exe, 'inp=footing', 'out=footing', f'ncpus={threads}'], folder, threads)
        if 'NUMGEO *END*' not in (folder / 'footing.log').read_text(errors='replace'):
            raise RuntimeError('numgeo did not finish')
        return read_numgeo(name, folder)


def write_csv(name, solver, rows):
    top, nodes = top_nodes(name)
    np.savetxt(ROOT / 'curves' / f'footing-{name}-{solver}.csv', rows[:, :2], delimiter=',', comments='', fmt='%.8g',
               header='pressure_kPa,centre_settlement_mm')
    np.savetxt(ROOT / 'curves' / f'footing-{name}-{solver}-surface.csv',
               np.column_stack([[nodes[n][0] for n in top], rows[-1, 1:]]), delimiter=',', comments='', fmt='%.8g',
               header='radius_m,settlement_mm')


def read_csv(name, solver, suffix=''):
    return np.loadtxt(ROOT / 'curves' / f'footing-{name}-{solver}{suffix}.csv', delimiter=',', skiprows=1)


def compare(name):
    """Print the differences between both solvers and return whether they are accepted."""
    ng, cc = read_csv(name, 'numgeo'), read_csv(name, 'calculix')
    p = np.union1d(ng[:, 0], cc[:, 0])
    p = p[p <= min(ng[-1, 0], cc[-1, 0])]
    gap = np.interp(p, cc[:, 0], cc[:, 1]) - np.interp(p, ng[:, 0], ng[:, 1])
    k = abs(gap).argmax()
    print(f'{name} mesh\n  centre at {ng[-1, 0]:g} kPa: numgeo {ng[-1, 1]:.4f} mm, CalculiX {cc[-1, 1]:.4f} mm '
          f'({100*(cc[-1, 1]/ng[-1, 1]-1):+.3f} %)')
    print(f'  largest difference over the loading path {abs(gap[k]):.4f} mm at {p[k]:g} kPa')
    a, b = read_csv(name, 'numgeo', '-surface'), read_csv(name, 'calculix', '-surface')
    np.testing.assert_allclose(a[:, 0], b[:, 0])
    difference = abs(a[:, 1]-b[:, 1])
    edge = (a[:, 0] > EDGE[name][0]) & (a[:, 0] < EDGE[name][1])
    for zone, text in ((~edge, 'without the footing edge'), (edge, 'at the footing edge')):
        i = np.where(zone, difference, -1).argmax()
        print(f'  largest difference of the surface at the end {difference[i]:.4f} mm at r = {a[i, 0]:g} m ({text})')
    complete = abs(ng[-1, 0]-PRESSURE) < 1e-3 and abs(cc[-1, 0]-PRESSURE) < 1e-3
    return complete and max(abs(gap[k]), difference[~edge].max()) <= LIMIT


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--mesh', choices=MESHES, help='default: both to compare, coarse to run')
    parser.add_argument('--ccx', type=Path)
    parser.add_argument('--numgeo', type=Path)
    parser.add_argument('--threads', type=int, default=8, help='threads per solver')
    parser.add_argument('--tangent', type=int, choices=(1, 2), default=1)
    parser.add_argument('--keep', type=Path, help='run in this folder and keep all output')
    parser.add_argument('--write-decks', type=Path, metavar='FOLDER')
    args = parser.parse_args()
    name = args.mesh or 'coarse'
    if args.write_decks:
        for solver, deck in (('calculix', calculix), ('numgeo', numgeo)):
            (args.write_decks / solver).mkdir(parents=True, exist_ok=True)
            (args.write_decks / solver / 'footing.inp').write_text(deck(name, args.tangent), newline='\n')
        return
    jobs = [(s, exe.resolve(strict=True)) for s, exe in (('calculix', args.ccx), ('numgeo', args.numgeo)) if exe]
    with ThreadPoolExecutor(2) as pool:
        results = pool.map(lambda j: solve(name, *j, args.threads, args.tangent, args.keep), jobs)
        for (solver, _), rows in zip(jobs, results):
            write_csv(name, solver, rows)
    meshes = [args.mesh] if args.mesh else [name] if jobs else MESHES
    if not all([compare(m) for m in meshes]):
        raise SystemExit('footing: outside the accepted differences')


if __name__ == '__main__':
    main()
