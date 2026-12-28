"""Join eight MPI ranks and plot this case's structured meridian."""
from pathlib import Path
import sys
import shutil
import h5py
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import distributed
import hf
import diagnose

run = Path(sys.argv[1])
out = run / 'results'
out.mkdir(exist_ok=True)
distributed.join(run, 8)
distributed.diagnostics(run, 8)
hf.post(run)
distributed.parallel_vtk(run, 8)
summary = diagnose.evaluate(run)
print(summary)
step = summary['steps']
for name in ('diagnostic.json', 'wall.csv', 'timing.txt'):
    shutil.copy(run / name, out / name)
with h5py.File(run / 'input.h5') as grid, h5py.File(run / 'latest.h5') as ck:
    assert step == ck['state'][0, 0]
    x, y = grid['nodes'][:, :2].T.reshape(2, 97, 49) * 1000
    U = ck['U'][:]
    T, Tv, p = ck['properties'][:, :3].T
    mach = np.linalg.norm(U[:, 1:4], axis=1) / U[:, 0] / ck['frozen_sound'][:, 0]
    assert np.all(np.isfinite(mach)) and min(p.min(), T.min(), Tv.min()) > 0
    print('T Tv p Mach ranges', [(v.min(), v.max()) for v in (T, Tv, p, mach)])

fig, axes = plt.subplots(3, 2, figsize=(12, 11), layout='constrained')
for ax in axes.flat:
    ax.set(aspect='equal', xlabel='x (mm)', ylabel='r (mm)')
    ax.add_patch(plt.Circle((0, 0), 7, color='#d6dde3'))
    ax.set(xlim=(-21, 21), ylim=(0, 21))
for ax in axes[0]:
    for a, b in ((x, y), (x.T, y.T)):
        ax.plot(a, b, color='#154867', lw=.35)
axes[0, 0].set_title('48 radial layers × 96 angles')
axes[0, 1].set(xlim=(-8.5, -6.5), ylim=(0, 1), title='Nose | first layer 37.5 µm')
for ax, z, label in zip(axes[1:].flat, (mach, p/1000, T, Tv),
                        ('Frozen Mach', 'Pressure (kPa)', 'T (K)', 'Tv (K)')):
    pc = ax.pcolormesh(x, y, z.reshape(96, 48), cmap='inferno', shading='flat')
    ax.set_title(label)
    fig.colorbar(pc, ax=ax, shrink=.78)
fig.suptitle(f'Air-5  /  axisymmetric sphere  /  flow →  /  iteration {step}')
fig.savefig(out / 'fields.png', dpi=165)

def read(name):
    return np.genfromtxt(run / name, names=True, delimiter=',')

w, h, m = map(read, ('wall.csv', 'history.csv', 'monitor.csv'))
angle = np.degrees(np.arctan2(w['y'], -w['x']))
q = w['q_total_W_m2']
assert len(w) == 96 and np.isclose(w['area'] @ q, m['heat_W'][-1])
print('heat W, peak W/m2, angle, Fx N, Cd, nose p Pa, rear p Pa',
      m['heat_W'][-1], q.max(), angle[q.argmax()], m['force_x_N'][-1],
      m['force_x_N'][-1]/(.5*.057437418348466406*3490**2*np.pi*.007**2),
      w['p_cell_Pa'][angle.argmin()], w['p_cell_Pa'][angle.argmax()])
fig, axes = plt.subplots(3, 2, figsize=(12, 10), layout='constrained')
for ax in axes.flat:
    ax.grid(alpha=.22)
    ax.set_xlabel('Iteration')
for key in summary['residual']:
    a = abs((h if key in h.dtype.names else m)[key])
    if a.max() > 0:
        axes[0, 0].semilogy(h['step'], a/(a.max() if a.max()>1e-14 else 1), label=key)
axes[0, 0].set_ylim(1e-9, 2)
axes[0, 0].axhline(1e-6, color='black', ls=':', lw=.8)
axes[0, 1].set_ylim(1e-8, 2)
axes[0, 1].axhline(1e-5, color='black', ls=':', lw=.8)
axes[0, 0].set_title('Normalized residuals')
axes[0, 0].legend(ncol=3, fontsize=7)
for key in ('mass_relative', 'energy_relative'):
    axes[0, 1].semilogy(m['step'], m[key], label=key)
axes[0, 1].legend()
for ax, key, label in zip(axes[1], ('heat_W', 'force_x_N'), ('Heat (W)', 'Axial force (N)')):
    ax.plot(m['step'], m[key])
    ax.set_ylabel(label)
for ax, z, label in zip(axes[2], (q/1e6, w['p_cell_Pa']/1000),
                        ('Wall heat flux (MW/m²)', 'Adjacent pressure (kPa)')):
    i = angle.argsort()
    ax.plot(angle[i], z[i])
    ax.set(xlabel='Angle from nose (deg)', ylabel=label, xlim=(0, 180))
fig.suptitle(f'Iteration history and surface profiles at step {step}')
fig.savefig(out / 'history.png', dpi=155)
