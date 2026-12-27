"""Regression cases. Run with ordinary Python, never -O."""
from check5 import *
from film_check5 import test
from dynamic_plic import K
from dataclasses import replace
def main():
    if not __debug__:raise ValueError('do not disable checks')
    p=make_folder("qa6")
    sc=Scene();s=sc.initial();x=s.fork();g=sc.geom.update(x.a)
    d=sc.d
    assert len(np.unique(g.host))==len(g.host)
    T=x.T.copy();T[g.host]=np.linspace(-1.5,3.,len(g.host))
    j,_=sc.geom.rates(g,x.a,T)
    assert np.array_equal(j,K*T[g.host]*g.dl) and j.min()<0<j.max()
    T[np.setdiff1d(np.arange(d.N),g.host)]+=31.
    assert np.array_equal(j,sc.geom.rates(g,x.a,T)[0])
    first,r=March(sc).step(x,HSTEP)
    assert r['limit']==0 and not r['rejected'] and x.wall.step==0 and not x.wall.pending
    m=March(sc);m.cfg=replace(sc.cfg,source_co=.65*r['peak_source_co'])
    z,t=m.step(x,HSTEP)
    ref,detail=short(sc,x,2,HSTEP/2)
    assert t['substeps']==2 and t['rejected']==1 and t['limit']==0
    err=diffstate(z,ref)
    assert max(err.values())<1.e-12
    m.cfg=replace(m.cfg,max_halvings=0)
    try:m.step(x,HSTEP)
    except ArithmeticError as why:assert 'subdivision exhausted' in str(why)
    else:raise AssertionError('failure expected')
    pristine=sc.initial()
    for key in x.wall.keys:assert np.array_equal(getattr(x.wall,key),getattr(pristine.wall,key))
    for key in ('a','T','U'):assert np.array_equal(getattr(x,key),getattr(pristine,key))
    assert x.wall.age==0 and x.wall.step==0 and not x.wall.pending
    f=x.wall.clone()
    i=int(np.argmax(f.Tw));f.delta[i]=2.e-6
    f.Tw[i]=TS+5.;f.alpha[i]=1.
    f.plan(HSTEP)
    assert f.m[i]>0 and np.array_equal(f.m,f.mraw)
    # Direct comparison with a macro request greater than the old cell cap.
    raw=np.zeros(len(g.host));raw[0]=3*V*d.area[g.host[0]]/HSTEP
    given=sources(d,x.wall.clone(),g,raw,x.a,HSTEP,'b24')
    assert np.array_equal(given[0],raw) and given[-1]==0
    write(p/'subcycle.json',dict(host_cells=len(g.host),geometric_fit_T=False,
        old_limit_exceeded_test_ratio=3,unchanged=True,film_evap_full_gas_kg_m3s=f.m[i],
        actual_initial_Co=r['peak_source_co'],forced_threshold=m.cfg.source_co,
        two_halves_errors=err,automatic=t,rejected_state_pristine=True))
    print('subcycle',err,flush=True)
    test(sc,p/'film.json')
    a,r=short(sc,x,8);a.save(p/'a.npz',sc.cfg)
    b,rr=short(sc,sc.restore(p/'a.npz'),4)
    c,rc=short(sc,x,12)
    e=diffstate(b,c);write(p/'restart.json',e)
    print('restart',e,flush=True)
    assert e['T']<1.e-7 and e['a']<1.e-8 and e['p']<.01
    fine,ff=short(sc,x,24,HSTEP*.5)
    def relative(a,b):return np.linalg.norm(a-b)/np.linalg.norm(b)
    err=dict(T_abs=maxabs(c.T-fine.T),alpha_abs=maxabs(c.a-fine.a),
             U_rel=relative(c.U,fine.U),p_rel=relative(c.p,fine.p),
             gas_gain_rel=abs(d.area@(c.a-fine.a))/abs(d.area@(fine.a-x.a)),
             mass_rel=abs(sum(a['macro']*a['dt'] for a in rc)/sum(a['macro']*a['dt'] for a in ff)-1))
    write(p/'halve.json',err);rows(p/'nominal.csv',rc);rows(p/'fine.csv',ff)
    print('halve',err,flush=True)
    grid,y,mapping,info=adapt(sc,a,p/'fine.npz')
    print('amr',info,flush=True);write(p/'amr.json',info)
    state,r=short(grid,y,3)
    rows(p/'refined.csv',r)
    print('passed',flush=True)
if __name__=='__main__':main()
