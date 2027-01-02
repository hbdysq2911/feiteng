"""CFF fields and same-instant mapping checks. Only run the volume audit on mesh changes."""
import h5py,numpy as np,math
from pathlib import Path

def fields(p):
    import seed_mesh as sm
    m=sm.read_mesh(p);alpha=sm.read_alpha(p,m)
    with h5py.File(sm.paired(p),'r') as f:
        T=sm.dense(f['results/1/phase-1/cells/SV_T'],len(m.zones)).ravel()
    if not np.all(np.isfinite(T[m.live])):raise ValueError('Missing cell temperature')
    return m,T,alpha

def export(p,out):
    m,T,alpha=fields(p)
    from monitor import frame
    frame(m,T,alpha,out.with_suffix(".png"))
    np.savez_compressed(out,T_cell_mixture_K=T[m.live],cell_id=np.flatnonzero(m.live)+1,
                       fluid_id=np.flatnonzero(m.fluid)+1,vapor_fraction=alpha[m.fluid])
def metrics(p):
    import seed_mesh as sm,follow_interface as fi
    m,T,alpha=fields(p)
    V=np.zeros(len(T))
    for i,x in sm.polygons(m,m.live):V[i]=sm.revolved_volume(x)
    if not np.all(V[m.live]>0):raise ValueError('Invalid cells')
    res=dict(active=int(m.live.sum()),Vg=float(V[m.fluid]@alpha[m.fluid]),film_kg=0.,area_m2=0.,max_delta_m=0.)
    for zone in (84,138,111):
        use=(m.zones==zone)&m.live
        res[str(zone)]=dict(mean_K=float((V[use]@T[use])/V[use].sum()),min_K=float(min(T[use])),max_K=float(max(T[use])))
    for xy,u in fi.film_history(p).values():
        area=math.pi*(xy[:,1]+xy[:,3])*np.hypot(xy[:,0]-xy[:,2],xy[:,1]-xy[:,3])
        res['area_m2']+=float(area.sum())
        res['film_kg']+=float(area@(u[:,0]*u[:,22]))
        res['max_delta_m']=max(res['max_delta_m'],float(max(u[:,0])))
    return res
def compare(x,y):
    for key in ['Vg','area_m2','film_kg','max_delta_m']:
        if not math.isclose(x[key],y[key],rel_tol=2e-6,abs_tol=1e-20):raise RuntimeError('Mapping changed '+key)
    for zone in ['84','111','138']:
        if abs(x[zone]['mean_K']-y[zone]['mean_K'])>0.01:raise RuntimeError('Mapping changed mean T in '+zone)
def adapt(B,solver,before,work,c,start,step):
    from server import store
    import follow_interface as fi
    receipt=fi.adapt_interface(solver,work,levels=c['levels'],buffer_layers=c['buffer'],coarsen=False,
             enable_axis_cleanup=True,accepted_case=before,max_active_cells=c['max_cells'])
    if not receipt['topology_changed']:return None
    if not receipt.get('protected_film_history_exact') or not receipt.get('udf_resumed'):
        raise RuntimeError('Missing history or binding after AMR')
    B.setup(solver,True)
    solver.settings.solution.monitor.residual.equations['energy'].absolute_criteria.set_state(1.e-13)
    B.native.demand(solver,'axis_drop_auto_status')
    after=B.sample(solver,work/'rebound.cas.h5',step,B.to_ticks(start))
    fi.verify_film_history(fi.film_history(before),after)
    x,y=metrics(before),metrics(after)
    store(work/'instant.json',dict(before=x,after=y))
    compare(x,y)
    return after
