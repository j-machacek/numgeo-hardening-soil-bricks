"""Figures of the documentation page CalculiX vs. numgeo from the archived results in curves/.

    python plot.py

Requires numpy and matplotlib. Writes docs/assets/figures/hs-mn-bricks-calculix-*.png.

22.12.2026, J. Machacek - Initial version
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

import cases

OUTPUT = cases.ROOT.parents[1] / 'docs/assets/figures'
INK, MUTED, GRID = '#302e44', '#605d70', '#eae6e1'
NUMGEO, CALCULIX = '#a05a2c', '#50469a'
SHORT = {'hostun': 'Hostun', 'till': 'Till'}


def read(name):
    """Strains and stresses (xx, yy, zz, xy) of numgeo and of CalculiX, compression negative."""
    a = np.genfromtxt(cases.ROOT / 'curves' / (name + '.csv'), delimiter=',', skip_header=1)
    return [(a[:, i:i+4], a[:, i+4:i+8]) for i in (1, 11)]


def draw(ax, x, native, umat, n=13, shift=.5, x_umat=None):
    """Line for numgeo and n markers for CalculiX, evenly spaced along the drawn curve."""
    x_umat = x if x_umat is None else x_umat
    ax.plot(x, native, color=NUMGEO, lw=2, solid_capstyle='round', zorder=2)
    path = np.concatenate([[0], np.cumsum(np.hypot(np.diff(x)/np.ptp(x), np.diff(native)/np.ptp(native)))])
    ids = np.unique(np.searchsorted(path, (np.arange(n)+shift)/n*path[-1]).clip(0, len(x)-1))
    ax.plot(x_umat[ids], umat[ids], ls='', marker='s', ms=5, mfc='white', mec=CALCULIX, mew=1.4, zorder=3)


def finish(fig, axes, name, top):
    for ax in np.ravel(axes):
        ax.locator_params(axis='y', nbins=5)
        ax.locator_params(axis='x', nbins=5, steps=[1, 2, 5, 10])
        ax.ticklabel_format(useOffset=False)
    handles = [plt.Line2D([], [], color=NUMGEO, lw=2, label='numgeo (native)'),
               plt.Line2D([], [], ls='', marker='s', ms=5, mfc='white', mec=CALCULIX, mew=1.4, label='CalculiX with the UMAT')]
    fig.legend(handles=handles, loc='upper center', ncol=2, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, top), h_pad=1.4, w_pad=1.2)
    fig.savefig(OUTPUT / f'hs-mn-bricks-calculix-{name}.png', dpi=200)
    plt.close(fig)


def label(ax, soil, x, y):
    """Name of the soil to the right of the end of its curve."""
    ax.annotate(SHORT[soil], (x, y), (6, 0), textcoords='offset points', fontsize=9.5, color=MUTED, va='center')


def limits(ax):
    """Room for the names at the right end."""
    ax.margins(.05, .08)
    low, high = ax.get_xlim()
    ax.set_xlim(low, high + .24*(high-low))


def triaxial():
    titles = {'cd': 'Compression', 'te': 'Extension', 'cdcyc': 'Compression, unloading', 'cdoc': 'Compression, OC'}
    fig, axes = plt.subplots(2, 4, figsize=(11, 5.4), sharex='col')
    for column, (path, title) in zip(axes.T, titles.items()):
        for soil in cases.SOILS:
            results = read(f'{soil}-{path}')
            x, x_umat = [100*abs(e[:, 1]) for e, _ in results]
            q = [abs(s[:, 1]-s[:, 0]) for _, s in results]
            volumetric = [-100*e[:, :3].sum(1) for e, _ in results]
            draw(column[0], x, *q, x_umat=x_umat)
            draw(column[1], x, *volumetric, x_umat=x_umat)
            label(column[0], soil, x[-1], q[0][-1])
            label(column[1], soil, x[-1], volumetric[0][-1])
        column[0].set_title(title, fontsize=11)
        column[1].set_xlabel('Axial strain (%)')
        for ax in column:
            ax.margins(y=.08)
        limits(column[1])
    axes[0, 0].set_ylabel('Deviatoric stress q (kPa)')
    axes[1, 0].set_ylabel('Volumetric compression (%)')
    finish(fig, axes, 'triaxial', .94)


def strain_paths(pressure):
    shear = ('dss', 'cyc', 'mixed')
    titles = {'oed': 'Oedometer', 'oedcyc': 'Oedometer, unloading', 'vol': 'Isotropic compression',
              'ps': 'Plane strain', 'un': 'Constrained unloading', 'dss': 'Simple shear', 'cyc': 'Cyclic simple shear',
              'mixed': 'Compression and shear'}
    fig, axes = plt.subplots(2, 4, figsize=(11, 5.7))
    for ax, (path, title) in zip(axes.flat, titles.items()):
        for soil in cases.SOILS:
            (strain, native), (strain_umat, umat) = read(f'{soil}-{path}{pressure}')
            if path in shear:
                x, x_umat = [100*e[:, 3] for e in (strain, strain_umat)]
                y = [s[:, 3] for s in (native, umat)]
            else:
                x, x_umat = [100*abs(e[:, 1]) for e in (strain, strain_umat)]
                y = [-s[:, 1] for s in (native, umat)]
            draw(ax, x, *y, n=25 if path == 'cyc' else 13, x_umat=x_umat)
            end = np.lexsort((abs(y[0]), x))[-1]  # largest strain, in cyclic tests the cycle with the largest stress
            label(ax, soil, x[end], y[0][end])
        ax.set_title(title, fontsize=11)
        ax.set_xlabel('Shear strain γxy (%)' if path in shear else 'Vertical extension (%)' if path == 'un'
                      else 'Vertical compression (%)')
        limits(ax)
    axes[0, 0].set_ylabel('Vertical stress (kPa)')
    axes[1, 0].set_ylabel('Vertical stress (kPa)')
    axes[1, 1].set_ylabel('Shear stress τxy (kPa)')
    finish(fig, axes, f'strain-paths-{pressure}', .94)


def footing():
    """One row per mesh with common axes: footing centre and surface at the end of loading."""
    fig, axes = plt.subplots(2, 2, figsize=(9.3, 7.4), sharex='col', sharey='col')
    for row, mesh, text in zip(axes, ('fine', 'coarse'), ('Fine mesh, 2500 elements', 'Coarse mesh, 256 elements')):
        for ax, suffix in zip(row, ('', '-surface')):
            native, umat = [np.loadtxt(cases.ROOT / 'curves' / f'footing-{mesh}-{s}{suffix}.csv', delimiter=',', skiprows=1)
                            for s in ('numgeo', 'calculix')]
            if suffix:
                native, umat = [a[a[:, 0] <= 4] for a in (native, umat)]
            else:
                end = native[-1, 0]
            # at the surface a marker at every node
            draw(ax, native[:, 0], native[:, 1], np.interp(native[:, 0], umat[:, 0], umat[:, 1]), n=1000 if suffix else 13,
                 shift=0 if suffix else .5)
        row[0].set(ylabel='Settlement (mm)', title=f'{text}: footing centre')
        row[1].set_title(f'Surface at {end:g} kPa')
        row[1].axvspan(0, 1, color='#f3efe9', lw=0, zorder=0)
        row[1].annotate('footing', (.5, 1), (0, -5), xycoords=('data', 'axes fraction'), textcoords='offset points',
                        fontsize=9.5, color=MUTED, ha='center', va='top')
    axes[1, 0].set_xlabel('Footing pressure (kPa)')
    axes[1, 1].set_xlabel('Distance from the axis (m)')
    for ax in axes[0]:
        ax.invert_yaxis()  # shared by the column
        ax.tick_params(labelbottom=True)
    for ax in axes.flat:
        ax.title.set_fontsize(11)
    finish(fig, axes, 'footing', .95)


if __name__ == '__main__':
    plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Open Sans', 'Segoe UI', 'DejaVu Sans'],
                         'font.size': 10.5, 'text.color': INK, 'axes.labelcolor': INK, 'axes.edgecolor': '#9996a3',
                         'xtick.color': MUTED, 'ytick.color': MUTED, 'axes.spines.top': False,
                         'axes.spines.right': False, 'axes.grid': True, 'axes.axisbelow': True, 'grid.color': GRID,
                         'grid.linewidth': .8})
    triaxial()
    for p in cases.PRESSURES:
        strain_paths(p)
    footing()
