"""Prescribed contact-line crossing on the supplied grid. A mechanism check only."""
from check5 import *
from cap5 import Capillary
def test(sc,file):
    d=sc.d;s=sc.initial();wall=s.wall;fw=wall.cell
    idx=int(np.argmin(abs(wall.x-.0012785923645206)+abs(wall.y-.002)))
    ci=fw[idx]
    # Exercise one wall crossing near the right contact. Prescribe alpha history
    # only for this test, not as a seed in the numerical time benchmarks.
    s.a[ci]=.05;wall.fresh(s.a,s.T)
    assert wall.delta.sum()==0 and wall.state[idx]==1
    front=sc.geom.update(s.a)
    cap=Capillary(d)
    before=[]
    for val in [.4997,.5003]:
        s.a[ci]=val
        fr=sc.geom.update(s.a,guard=False)
        _,rm,diag=cap.compute(s.a,fr,s.U,HSTEP)
        # Prescribed sweep times chosen to keep Ca in the deposition regime.
        dt=2.e-7
        wall.plan(dt)
        b,dr,rw,lost=commit(d,wall,s.a,s.T,rm,sc.cfg.film)
        before.append(dict(alpha=val,born=b,tag_loss=lost,delta=wall.delta[idx],ca=wall.last_ca[idx],
                     state=int(wall.state[idx]),reject=int(wall.last_reject[idx]),rm=rm[idx]))
    if not wall.delta[idx]>DRY:raise AssertionError(before)
    m0=L*wall.A@wall.delta
    assert sc.cfg.film!='tag' or np.all(wall.delta*wall.A<=(1-s.a[fw])*wall.V+1.e-22)
    first=s.fork()
    m=March(sc)
    z,r=m.step(first,HSTEP)
    if not (r['ml']>0. and r['heat_err']<1.e-4 and r['gas_err']<1.e-4):raise AssertionError(r)
    # A prescribed rewet step tests ledger closure independently of phase transport.
    sw=z.wall
    sw.plan(HSTEP);a=z.a.copy();a[ci]=.05
    ret=commit(d,sw,a,z.T,rm,sc.cfg.film)
    assert ret[2]==1 and sw.delta[idx]==0. and maxabs(sw.balance())<1.e-15
    report=dict(mode=sc.cfg.film,cell=int(ci),crossing=before,initial_inventory=m0,
                resolved_evaporation_step=r,rewet=int(ret[2]),balance=maxabs(sw.balance()))
    write(file,report)
    print(sc.cfg.film,before[-1],r['ml'],r['mixture_defect'],flush=True)
if __name__=='__main__':
    p=make_folder('film')
    for kind in ('b24',):test(Scene(cfg=Config(film=kind)),p/(kind+'.json'))

