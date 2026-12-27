"""Window boundary AMR. No independent branch regrids."""
from scene5 import *
import adapt5

def measures(d,s):
    rho=L*(1-s.a[d.fl])+V*s.a[d.fl]
    mom=(d.area[d.fl]*rho)@s.U
    return np.array([d.area@s.a,d.cap(s.a)@s.T,mom[0],mom[1],L*(s.wall.A@s.wall.delta)])

def adapt(scene,s,path,rings=2,old=None,thermal='native'):
    if not s.wall.ready or s.wall.pending:raise ValueError('uncommitted film')
    if old is None:
        if scene.template.sha!=hashlib.sha256(MESH.read_bytes()).hexdigest():raise ValueError('Need old mapping')
        a0=s.a
    else:
        a0,_,_=adapt5.coarsen(old,s.a,s.T,s.U)
    grid,mp=adapt5.refine(MESH,a0,rings=rings)
    if old is not None and np.array_equal(mp['marked'],old['marked']):
        return scene,s,old,dict(changed=False,marked=len(mp['marked']),n=scene.d.N)
    if old is None:
        a,T,U=adapt5.transfer(mp,s.a,s.T,s.U,plic=scene.geom)
    else:
        a,T,U=adapt5.regrid(old,mp,s.a,s.T,s.U)
    with Path(path).open('xb') as fh:np.savez(fh,**grid)
    new=Scene(path,scene.cfg)
    if thermal!='native':raise ValueError('Host thermal mode required')
    f=new.template.clone()
    if not np.array_equal(s.wall.fid,f.fid) or not np.array_equal(s.wall.A,f.A) or not np.array_equal(f.cell,s.wall.cell):
        raise ValueError('Refinement modified protected walls')
    for k in f.keys:setattr(f,k,getattr(s.wall,k).copy())
    f.step=s.wall.step; f.age=s.wall.age; f.ready=True
    if not np.array_equal(a[f.cell],f.alpha):raise ValueError('wall mismatch')
    state=State(a,T,U,f)
    before=measures(scene.d,s);after=measures(new.d,state);delta=after-before
    if np.any(abs(delta)>[2e-17,1e-8,1e-13,1e-13,1e-20]):raise ArithmeticError(('remap imbalance',delta))
    # On a topology change old q/af cannot be used as arrays with new face numbers.
    # The next operator interpolates, projects, and computes matched swept fractions.
    info=dict(changed=True,thermal=thermal,marked=len(mp['marked']),n=new.d.N,delta_gas_area=delta[0],
              delta_sensible=delta[1],delta_px=delta[2],delta_py=delta[3],delta_film=delta[4])
    return new,state,mp,info

