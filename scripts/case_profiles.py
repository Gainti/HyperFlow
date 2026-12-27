"""Plot the repository Sod test and archived Nonaka near-axis cell rows."""
import argparse
from pathlib import Path

import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

cases = Path('cases')
plt.rcParams.update({'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.grid': True, 'grid.alpha': .2, 'font.size': 10})


def sod(directory):
    out = cases/'verification/sod/results'
    with h5py.File(directory/'latest.h5') as h:
        assert h['state'][1, 0] == .2
        u = h['U'][:]
    np.testing.assert_allclose(u.mean(0)[[0, 1, 4]], [.5625, .18, 1.375], atol=1e-9)
    x = (np.arange(200)+.5)/200
    # Same gamma=1.4 wave speeds and star states as tests/test_flow.py.
    xi = (x-.5)/.2
    a = np.sqrt(1.4)
    fan = (5-xi/a)/6
    regions = [xi < -a, xi < -.07027281, xi < .92745262, xi < 1.75215573]
    exact = np.array([np.select(regions, values, default=right) for values, right in [
        ([1, fan**5, .42631943, .26557371], .125),
        ([0, 5*(a+xi)/6, .92745262, .92745262], 0),
        ([1, fan**7, .30313018, .30313018], .1)]])
    reference = np.loadtxt(out.parent/'reference/exact.csv', delimiter=',', skiprows=1)
    np.testing.assert_allclose(reference.T, np.vstack((x, exact)), atol=1e-14, rtol=0)
    numerical = np.array([u[:, 0], u[:, 1]/u[:, 0],
                          .4*(u[:, 4]-.5*np.sum(u[:, 1:4]**2, axis=1)/u[:, 0])])
    errors = np.mean(abs(numerical-exact), axis=1)
    print('Sod L1', errors)
    assert errors[0] < .012
    np.savetxt(out/'sod.csv', np.column_stack((x, numerical.T, exact.T)), delimiter=',',
               header='x,rho,u,p,rho_exact,u_exact,p_exact', comments='')
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6), layout='constrained')
    fig.suptitle('Sod shock tube   /   200 cells   /   t = 0.2')
    for ax, name, q, ref, err in zip(axes, ['Density', 'Velocity', 'Pressure'], numerical, exact, errors):
        ax.plot(x, ref, color='#132f49', label='Exact')
        ax.plot(x, q, '.', ms=3, color='#d65024', label='HLLC')
        ax.set(xlabel='x (m)', title=f'{name}    L1 = {err:.5f}')
    axes[0].legend()
    fig.savefig(out/'sod.png', dpi=170)


def nonaka():
    out = cases/'engineering/nonaka/results'
    fig, axes = plt.subplots(2, 3, figsize=(12, 6), layout='constrained')
    fig.suptitle('Nonaka   /   near-axis cell centres   /   numerical profiles')
    for key, label, color in [('b', '16×16', '#cc542a'), ('d', '24×24', '#15577c')]:
        data = np.loadtxt(out/f'nonaka-{key}.csv', delimiter=',', skiprows=1)
        np.testing.assert_allclose(data[:, 5:].sum(1), 1, atol=1e-12, rtol=0)
        distance = np.hypot(*data[:, :2].T)*1000-7
        shock = np.loadtxt(out/f'shock-{key}.csv', delimiter=',', skiprows=1)[0]
        for ax, i, name in zip(axes.flat, [2, 5, 6, 7, 8, 9],
                               ['Temperature (K)', 'N', 'O', 'NO', 'N₂', 'O₂']):
            ax.plot(distance, data[:, i], '.-', color=color, label=label)
            ax.axvline(np.hypot(*shock[:2])*1000-7, color=color, alpha=.45, ls=':')
            ax.set(xlim=(0, 2), title=name if i == 2 else 'Mass fraction  /  '+name)
        axes[0, 0].plot(distance, data[:, 3], '--', color=color)
    axes[0, 1].legend()
    fig.supxlabel('Distance from sphere (mm)     •     solid T, dashed Tv, dotted shock position')
    fig.savefig(out/'nonaka-profiles.png', dpi=170)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='case', required=True)
    commands.add_parser('sod').add_argument('directory', type=Path)
    commands.add_parser('nonaka')
    args = parser.parse_args()
    if args.case == 'sod':
        sod(args.directory)
    else:
        nonaka()
