"""Sample the eight RAM C-II probe heights. Run from solver with scripts/env.sh."""
import sys
from tempfile import TemporaryDirectory
from pathlib import Path
import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy
from matplotlib import pyplot as plt
from matplotlib.collections import PolyCollection
from ramc import R, angle, xt
from diagnose import evaluate

def diagnostics(folder):
    # Include pre-restart peaks and discard any uncheckpointed tail.
    marker=folder/'restart.txt'
    if not marker.exists():
        return evaluate(folder)
    def history(root, filename):
        lines=(root/filename).read_text().splitlines()
        marker=root/'restart.txt'
        if not marker.exists() or lines[1].startswith("1,"):
            return lines
        first=int(lines[1].split(',')[0])
        prefix=history(Path(marker.read_text()).parent,filename)
        return prefix[:first]+lines[1:]
    with TemporaryDirectory() as path:
        tmp=Path(path)
        for filename in ['history.csv','monitor.csv']:
            combined=history(folder,filename)
            assert all(int(row.split(',')[0])==i for i,row in enumerate(combined[1:],1))
            (tmp/filename).write_text('\n'.join(combined)+'\n')
        result=evaluate(tmp)
        (folder/'diagnostic.json').write_text((tmp/'diagnostic.json').read_text())
        return result


def sample(folder):
    reader=vtk.vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(folder/'field.vtu'))
    reader.Update()
    mesh=reader.GetOutput()
    loc=vtk.vtkCellLocator()
    loc.SetDataSet(mesh)
    loc.BuildLocator()
    def data(key):
        return vtk_to_numpy(mesh.GetCellData().GetArray(key)).ravel()
    ne=data('ne')
    assert np.isfinite(ne).all() and ne.min()>=0
    origin=np.array([1.234,R*np.cos(angle)+(1.234-xt)*np.tan(angle),0])
    normal=np.array([-np.sin(angle),np.cos(angle),0])
    ref=np.genfromtxt('references/ramc21.csv',delimiter=',',names=True)
    d=ref['d_cm']
    measured=17+(ref['y11']-ref['y_curve_at_230k'])/64.5
    compare=folder.name in ('final20','rake','ref12','ref20','t230000','s230000')
    points=origin+d[:,None]*normal/100
    cells=np.array([loc.FindCell(p) for p in points])
    if min(cells)<0:
        raise ValueError('probe outside domain')
    out=Path('reports')/('ramc-'+folder.name)
    tab=np.c_[d,points[:,:2],data('cell_id')[cells],ne[cells],np.log10(ne[cells])]
    columns='distance_cm,x_m,r_m,cell_id,ne_m-3,log10_ne'
    if folder.name=='rake' and len(set(cells))!=8:
        raise ValueError('probe cells overlap')
    if compare:
        tab=np.c_[tab,measured,tab[:,5]-measured]
        columns+=',rough_fig21_log10_ne,delta_log10'
    np.savetxt(out.with_suffix('.csv'),tab,delimiter=',',header=columns,comments='')
    diag=diagnostics(folder)
    print(folder,diag['debug_pass'],max(diag['residual'].values()),diag['budget'],diag['drift']['peak_ne'],ne.max(),data('T').max(),data('Tv').max(),tab[:,3:].round(2))
    xy=vtk_to_numpy(mesh.GetPoints().GetData())[:,:2]
    polys=[xy[[mesh.GetCell(i).GetPointId(j) for j in range(4)]] for i in range(len(ne))]
    fig,axes=plt.subplots(2,2,figsize=(11,6),layout='constrained')
    for ax,val,title in zip(axes.flat,[data('T'),data('Tv'),np.log10(np.maximum(ne,1e13))],
                            ['T (K)','Tv (K)','log10 ne (1/m³), floor 13 for display']):
        art=PolyCollection(polys,array=val,cmap='inferno',edgecolors='face',linewidth=.15)
        ax.add_collection(art)
        ax.autoscale()
        ax.set_aspect('equal')
        ax.set_title(title)
        ax.set(xlabel='x (m)',ylabel='r (m)')
        fig.colorbar(art,ax=ax,shrink=.75)
    axes[1,0].plot(*points[:,:2].T,'c.',ms=3)
    ax=axes[1,1]
    ax.plot(d,tab[:,5],'o-',label='Air-11 cell averages')
    if compare:
        ax.plot(d,measured,'x',label='Fig. 21 rough visual estimates')
    ax.set(xlabel='Wall distance (cm)',ylabel='log10 ne (1/m³)',title='Probe rake at x = 1.234 m')
    ax.legend(fontsize=8)
    ax.grid(alpha=.25)
    fig.suptitle('RAM C-II   /   '+folder.name+'   /   '+str(len(ne))+' cells   /   '+str(diag['steps'])+' steps   /   steady check '+('passed' if diag['debug_pass'] else 'failed'))
    fig.savefig(out.with_suffix('.png'),dpi=155)
    plt.close(fig)

if __name__=='__main__':
    for name in sys.argv[1:]:
        sample(Path(name))
