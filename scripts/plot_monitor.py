"""Plot the four monitor groups and final cell diagnostics for a 2-D implicit Air run."""
from pathlib import Path
import sys

import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy


def plot(folder, output):
    rows = np.genfromtxt(folder/'convergence.csv', names=True, delimiter=',', ndmin=1)
    reader = vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(folder/'field.vtu'))
    reader.Update()
    grid = reader.GetOutput()
    cells = grid.GetCellData()
    points = vtk_to_numpy(grid.GetPoints().GetData())[:, :2]*1000
    polygons = []
    for i in range(grid.GetNumberOfCells()):
        cell = grid.GetCell(i)
        if cell.GetCellDimension() != 2:
            raise ValueError('Expected a planar or axisymmetric mesh')
        polygons.append(points[[cell.GetPointId(j) for j in range(cell.GetNumberOfPoints())]])

    fig, axes = plt.subplots(3, 2, figsize=(11, 11), constrained_layout=True,
                             gridspec_kw={'height_ratios': [1, 1, 1.65]})
    step = rows['step']
    for ax, suffix, title in zip(axes[0], (False, True),
                                 ('Equation residuals', 'Boundary imbalance')):
        for name in rows.dtype.names:
            if (name.endswith('_relative') if suffix else name.startswith('R_')):
                label = name.removeprefix('R_').removesuffix('_relative')
                ax.semilogy(step, np.where(rows[name]>0, rows[name], np.nan), label=label)
        ax.set_title(title)
        ax.legend(ncol=4, fontsize=8)
    heat, health = axes[1]
    heat.plot(step, rows['heat_W']/1000, color='#ad3917')
    heat.set_ylabel('Integrated heat / kW', color='#ad3917')
    force = heat.twinx()
    force.plot(step, rows['force_x_N'], color='#245890')
    force.set_ylabel('Axial force / N', color='#245890')
    for key in ('fallback_fraction', 'limited_fraction', 'min_alpha'):
        health.plot(step, rows[key], label=key, lw=1)
    health.legend(fontsize=8, ncol=3)
    for ax in axes[:2].flat:
        ax.grid(alpha=.2)
        ax.set_xlabel('Iteration')
    for ax, key, title, cmap in zip(axes[2], ('fallback_count', 'T'),
                                   ('Cumulative fallback / %', f'T / K at step {int(step[-1])}'),
                                   ('magma', 'viridis')):
        values = vtk_to_numpy(cells.GetArray(key))
        if key == 'fallback_count':
            values = 100*values/vtk_to_numpy(cells.GetArray('sweeps'))
        field = PolyCollection(polygons, array=values, cmap=cmap, edgecolors='face', linewidths=.25)
        if key == 'fallback_count':
            field.set_clim(0, 100)
        ax.add_collection(field)
        ax.autoscale_view()
        ax.set(aspect='equal', xlabel='x / mm', ylabel='r / mm', title=title)
        fig.colorbar(field, ax=ax, shrink=.82)
    fig.savefig(output, dpi=155)
    plt.close(fig)


if __name__ == '__main__':
    plot(Path(sys.argv[1]), Path(sys.argv[2]))
