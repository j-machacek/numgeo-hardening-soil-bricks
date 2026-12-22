"""Soils and loading paths of the comparison CalculiX/UMAT vs. native numgeo.

Every case is defined once here; python cases.py writes the input files of both solvers to calculix/ and
numgeo/. Units: m, kN, kPa. Compression is negative, y is the vertical (axial) direction, gamma_xy is the
engineering shear strain.

22.12.2026, J. Machacek - Initial version
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent

# E50, Eoed, Eur, m, c, phi, psi, nu, pref, K0nc, Rf, Ei, alpha, Hpp, gamma07, G0. The internal constants Ei, alpha
# and Hpp are given explicitly, so that both solvers use the same numbers and none of them calibrates.
SOILS = {
    'hostun': [30e3, 30e3, 90e3, 0.55, 0, 42, 16, 0.25, 100, 0.4, 0.9, 65.5e3, 1.46, 72028, 2e-4, 108e3],
    'till': [8.5e3, 6.15e3, 25.75e3, 0.7, 6, 28, 6, 0.29, 100, 0.8, 0.9, 15.46e3, 0.517, 9608, 3e-4, 60e3]}
LABELS = {'hostun': 'Dense Hostun sand', 'till': 'Glacial till'}

MONOTONIC = [(0, 0), (1, 1)]
UNLOAD_RELOAD = [(0, 0), (.4, .5), (.6, .4), (1, 1)]
CYCLES = [(0, 0), (.1, 1), (.3, -1), (.5, 1), (.7, -1), (.9, 1), (1, 0)]

# Strain paths: (eps_xx, eps_yy, eps_zz, gamma_xy) for the amplitude 1, amplitude, title
STRAIN = {
    'oed': ((0, -.01, 0, 0), MONOTONIC, 'Oedometer'),
    'oedcyc': ((0, -.01, 0, 0), UNLOAD_RELOAD, 'Oedometer, unloading and reloading'),
    'vol': ((-.002, -.002, -.002, 0), MONOTONIC, 'Isotropic compression'),
    'ps': ((.0015, -.004, 0, 0), MONOTONIC, 'Plane strain compression'),
    'un': ((0, 1e-4, 0, 0), MONOTONIC, 'Constrained unloading'),
    'dss': ((0, 0, 0, .015), MONOTONIC, 'Simple shear'),
    'cyc': ((0, 0, 0, .002), CYCLES, 'Cyclic simple shear'),
    'mixed': ((0, -.0025, 0, .005), MONOTONIC, 'Compression and shear')}
PRESSURES = (10, 100)
# Drained triaxial tests at 100 kPa: axial strain for the amplitude 1, amplitude, initial preconsolidation, title
TRIAXIAL = {
    'cd': (-.03, MONOTONIC, 0, 'Drained triaxial compression'),
    'te': (.02, MONOTONIC, 0, 'Drained triaxial extension'),
    'cdcyc': (-.02, UNLOAD_RELOAD, 0, 'Triaxial compression, unloading and reloading'),
    'cdoc': (-.03, MONOTONIC, 400, 'Triaxial compression, overconsolidated')}
INCREMENTS = 200


def all_cases():
    for soil in SOILS:
        for path in TRIAXIAL:
            yield soil + '-' + path
        for path in STRAIN:
            for p in PRESSURES:
                yield f'{soil}-{path}{p}'


def split(name):
    """Soil, path and vertical start pressure of a case."""
    soil, path = name.split('-')
    if path in TRIAXIAL:
        return soil, path, 100
    p = next(p for p in sorted(PRESSURES, reverse=True) if path.endswith(str(p)))
    return soil, path[:-len(str(p))], p


def definition(name):
    soil, path, p = split(name)
    k0 = SOILS[soil][9] if path.startswith('oed') else 1.
    stress = [-k0*p, -float(p), -k0*p]
    if path in TRIAXIAL:
        axial, amplitude, pp, title = TRIAXIAL[path]
        return dict(soil=soil, triaxial=True, strain=(None, axial, None, 0), amplitude=amplitude, stress=stress,
                    pp=pp, title=title)
    strain, amplitude, title = STRAIN[path]
    if path == 'un' and p == 10:
        strain = tuple(.2*e for e in strain)  # the soil would otherwise be unloaded into tension
    return dict(soil=soil, triaxial=False, strain=strain, amplitude=amplitude, stress=stress, pp=0, title=title)


def fmt(values, per_line=8):
    text = [f'{v:.10g}' for v in values]
    return ''.join(', '.join(text[i:i+per_line]) + '\n' for i in range(0, len(text), per_line))


CORNERS = [(0, 0), (1, 0), (1, 1), (0, 1)]


def displacement(xyz, strain):
    ex, ey, ez, gamma = strain
    x, y, z = xyz
    return x*ex + y*gamma, y*ey, z*ez


def calculix(name):
    """Two C3D8 elements on top of each other in z. All nodes are prescribed on the strain paths; in the triaxial
    tests x and z are free and the lateral pressure acts on the faces."""
    d = definition(name)
    nodes = {4*k+i+1: (x, y, .5*k) for k in range(3) for i, (x, y) in enumerate(CORNERS)}
    s = f'*Heading\nnumgeo-hardening-soil-bricks | {LABELS[d["soil"]]} | {d["title"]}\n'
    s += f'** Written by cases.py. Unit cube, stresses in kPa\n*Node, nset=ALL\n'
    s += ''.join(f'{n}, {x}, {y}, {z}\n' for n, (x, y, z) in nodes.items())
    s += '*Element, type=C3D8, elset=SOIL\n1, 1, 2, 3, 4, 5, 6, 7, 8\n2, 5, 6, 7, 8, 9, 10, 11, 12\n'
    for label, axis, value in (('XMIN', 0, 0), ('YMIN', 1, 0), ('YMAX', 1, 1), ('ZMIN', 2, 0)):
        s += f'*Nset, nset={label}\n' + ', '.join(str(n) for n, c in nodes.items() if c[axis] == value) + '\n'
    s += '*Solid Section, elset=SOIL, material=ABAQUSHARDENING-SOIL-MN-BRICKS\n,\n'
    s += '*Material, name=ABAQUSHARDENING-SOIL-MN-BRICKS\n*Depvar\n73\n*User Material, constants=17\n'
    s += '** 16 material constants, tangent operator (2 = consistent) and the temperature, which CalculiX requires\n'
    s += fmt(SOILS[d['soil']] + [2, 0])
    s += '*Initial Conditions, type=STRESS\n'
    s += ''.join(f'{e}, {ip}, ' + fmt(d['stress'] + [0, 0, 0]) for e in (1, 2) for ip in range(1, 9))
    if d['pp']:
        s += '*Initial Conditions, type=SOLUTION\n** element, point, SDV1 to SDV6 (SDV3 = preconsolidation stress), SDV7 to SDV73\n'
        rest = fmt([0]*67)
        s += ''.join(f'{e}, {ip}, 0, 0, {d["pp"]}, 0, 0, 0\n{rest}' for e in (1, 2) for ip in range(1, 9))
    s += '*Amplitude, name=PATH\n' + ''.join(f'{t}, {v}\n' for t, v in d['amplitude'])
    s += '*Amplitude, name=CONSTANT\n0, 1\n1, 1\n'
    step = 1/INCREMENTS
    s += f'*Step, inc=100000\n*Static\n{step}, 1., 1.e-6, {step}\n'
    if d['triaxial']:
        s += '*Controls, parameters=FIELD\n1.e-6, 1.e-5\n'
        s += '*Boundary\nXMIN, 1, 1\nYMIN, 2, 2\nZMIN, 3, 3\n'
        s += f'*Boundary, amplitude=PATH\nYMAX, 2, 2, {d["strain"][1]}\n'
        # x = 1: face 4 of both elements, z = 1: face 2 of element 2
        s += f'*Dload, amplitude=CONSTANT\nSOIL, P4, {-d["stress"][0]:g}\n2, P2, {-d["stress"][2]:g}\n'
    else:
        s += '*Boundary, amplitude=PATH\n'
        for n, xyz in nodes.items():
            s += ''.join(f'{n}, {i}, {i}, {u + 0:.10g}\n' for i, u in enumerate(displacement(xyz, d['strain']), 1))
    return s + '*El Print, elset=SOIL, frequency=1\nS, E, SDV\n*End Step\n'


def numgeo(name):
    """One u8-solid-3d element."""
    d = definition(name)
    nodes = {4*k+i+1: (x, y, k) for k in range(2) for i, (x, y) in enumerate(CORNERS)}
    s = f'** numgeo-hardening-soil-bricks | {LABELS[d["soil"]]} | {d["title"]}\n'
    s += '** Written by cases.py. Unit cube, stresses in kPa\n*Node\n'
    s += ''.join(f'{n}, {x}, {y}, {z}\n' for n, (x, y, z) in nodes.items())
    s += '*Element, type=u8-solid-3d\n1, 1, 2, 3, 4, 5, 6, 7, 8\n*Elset, elset=soil\n1\n'
    s += ''.join(f'*Nset, nset=n{n}\n{n}\n' for n in nodes)
    s += '*Material, name=soil, phases=1\n*Mechanical=Hardening-Soil-MN-Bricks\n' + fmt(SOILS[d['soil']])
    s += '*Optional mechanical parameter\ntangent, 2\n*Density\n1.8\n*Assign material, elset=soil, material=soil\n'
    s += '*Initial conditions, type=stress, homogeneous\nsoil, ' + fmt(d['stress'])
    if d['pp']:
        s += f'*Initial conditions, type=state variables, default\nsoil, stress-precon, {d["pp"]}\n'
    s += '*Amplitude, name=path, type=tabular\n' + ''.join(f'{t}, {v}\n' for t, v in d['amplitude'])
    step = 1/INCREMENTS
    s += f'*Step, name=loading, inc=100000, maxiter=40\n*Static\n{step}, 1, 1e-6, {step}\n*Solver, pardiso\n'
    if d['triaxial']:
        s += '*Controls, u, modify\n1.e-6, 1.e-8, 1.e-9, 1.e-12, 1.e-12, 1.\n'
    s += '*Boundary, amplitude=path\n'
    for n, xyz in nodes.items():
        strain = [e or 0 for e in d['strain']]
        for i, u in enumerate(displacement(xyz, strain), 1):
            if not d['triaxial'] or i == 2 or xyz[i-1] == 0:
                s += f'n{n}, u{i}, {u + 0:.10g}\n'
    if d['triaxial']:
        # nodal forces of the lateral pressure on the faces x = 1 and z = 1
        for n, xyz in nodes.items():
            for i, axis in ((0, 'x'), (2, 'z')):
                if xyz[i] == 1:
                    s += f'*Cload, instant\nn{n}, {axis}, {d["stress"][i]/4:.10g}\n'
        first = None
        for n, xyz in nodes.items():
            for i in (0, 2):
                if xyz[i] == 1:
                    if first is None:
                        first = f'n{n}, u{i+1}'
                    else:
                        s += f'*Equation\n{first}, n{n}, u{i+1}\n'
    s += '*Output, print\n*Frequency=1\n*Integration point, elset=soil\ns, e, stress-precon, strain-dev-pl\n'
    return s + '*End step\n*End input\n'


def write():
    for solver, deck in (('calculix', calculix), ('numgeo', numgeo)):
        folder = ROOT / solver
        folder.mkdir(exist_ok=True)
        for name in all_cases():
            (folder / (name + '.inp')).write_text(deck(name), newline='\n')


if __name__ == '__main__':
    write()
    print(len(list(all_cases())), 'cases written')
