"""3-D mechanical checks. No laboratory validation is implied."""
from volume6 import *
def main():
    if not __debug__:raise ValueError('requires assertions')
    p=output('qa')
    g=Volume(1)
    unit=np.array([[1.,0.,0.],[0.,0.,1.],[1.,1.,0.],[1.,1.,1.]])
    unit/=np.linalg.norm(unit,axis=1)[:,None]
    _,a=plic(np.full(4,.5),unit,1.)
    expected=np.array([1.,1.,math.sqrt(2),3*math.sqrt(3)/4])
    assert np.allclose(a,expected,atol=1e-11,rtol=0)
    t=np.array([2.,-2.,1.e4])
    hosts=np.array([0,1])
    assert np.array_equal(macro_rate(t,hosts,np.ones(2),np.zeros(3)),[2*K,-2*K])
    s=g.seed()
    pre={k:np.copy(v) for k,v in s.items()}
    # Excessive source request is rejected before pressure assembly. No clipping.
    try:g.plan(s,.001)
    except Retry as err:assert str(err)=='source Co'
    else:raise AssertionError('unrejected source')
    assert all(np.array_equal(v,pre[k]) for k,v in s.items())
    step=31.25e-9
    r,logs,rejected=g.integrate(s,step*8,step)
    a1,_,_=g.integrate(s,4*step,step)
    g.save(p/'mid.npz',a1)
    z,_,_=g.integrate(g.load(p/'mid.npz'),4*step,step)
    restart={key:maxabs(r[key]-z[key]) for key in ('U','alpha','theta','q','p','delta','af','evap','returned')}
    assert max(restart.values())<1e-12
    small,_,_=g.integrate(s,step*8,step*.5)
    def rel(k):return np.linalg.norm(r[k]-small[k])/np.linalg.norm(small[k])
    # One prescribed crossing on a geometrically eligible wall. Supply a
    # known sectional curvature and a connected label for this unit test.
    f=g.seed()
    idx=np.flatnonzero(f['wet_ok']&g.valid)[0]
    wa=f['prev'].copy();f['prev'][idx]=.4999;wa[idx]=.5001
    joining=np.zeros(len(wa),bool);joining[idx]=True
    born=film_commit(f,wa,f['delta'],np.full_like(wa,4000.),np.full_like(wa,.001),joining,g.valid,1.e-6,g.A)
    delta=born['delta']
    assert delta[idx]>DRY and sum(born['born'])==1
    v=wa.copy();v[idx]=1.
    new,m,frac=film_plan(delta,np.full_like(wa,5.),step,g.A)
    assert m[idx]>0
    off=film_commit(born,v,new,wa,wa,joining,g.valid,step,g.A)
    v[idx]=0.
    ret=film_commit(off,v,off['delta'],wa,wa,joining,g.valid,step,g.A)
    assert ret['rewet'][idx]==1 and ret['delta'][idx]==0
    assert maxabs(ret['deposit']-ret['evap']-ret['returned'])<1e-17
    report(p,g,r,logs,rejected,dict(max_ns=31.25,duration_ns=250))
    r0=dict(restart_max=restart,half_step=dict(alpha=maxabs(r['alpha']-small['alpha']),
       T_K=maxabs(r['theta']-small['theta']),u_rel=rel('U'),p_rel=rel('p'),
       gas_gain_rel=abs(np.sum(r['alpha']-small['alpha'])/np.sum(small['alpha']-s['alpha']))),
       areas=a.tolist(),artificial_birth_m=delta[idx],evap_in_vapour_kg_s=m[idx],rewet=int(ret['rewet'][idx]),
       forced_source_rejected=True,untouched=True)
    with (p/'verify.json').open('x') as w:json.dump(r0,w,indent=2)
    print(p,r0)
if __name__=='__main__':main()
