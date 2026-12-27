"""Out-of-sample time slicing benchmark with physical fine steps and serial fallback."""
from planar5 import *
from nn.predict import train,jump
import statistics
def energy_constraint(scene,h,lag,dt,model,raw):
    s,info=jump(scene,h,lag,dt,model)
    if raw:return s,info
    # Forecast total sensible energy from the last four accepted increments.
    # The minimum heat-capacity weighted correction is constant on this
    # chosen support: moving mixed cells only. No copper or pure-phase edits.
    d=scene.d
    E=[float(d.cap(q.a)@q.T) for q in h[-5:]]
    de=np.diff(E)
    target=lag*de[-1]+.5*lag*(lag+1)*(de[-1]-de[0])/3
    C=d.cap(s.a)
    predicted=float(np.sum(C*s.T-d.cap(h[-1].a)*h[-1].T))
    mask=(s.a>1.e-5)&(s.a<1.-1.e-5)&(~d.solid)
    if not mask.any():raise ArithmeticError('no moving front for energy constraint')
    correction=(target-predicted)/C[mask].sum()
    if not np.isfinite(correction) or abs(correction)>.05:raise ArithmeticError('coarse sensible correction too large')
    s.T[mask]+=correction
    s.wall.Tw=s.wall.surface(s.a,s.T)
    info.update(energy_goal_J_m=target,unadjusted_J_m=predicted,coarse_shift_K=correction)
    return s,info
def experiment(a):
    dt=a.ns*1.e-9
    if not __debug__ or not (0<dt<1.e-6 and 1<=a.repeat<=12 and 1<=a.tail<a.n//max(a.parts)
        and min(a.parts)>=2 and 1<=a.workers<=8 and a.warm>=a.n-a.n//max(a.parts)-a.tail+8):
        raise ValueError("Invalid schedule, history or dt")
    p=make_folder('neural')
    write(p/'input.json',vars(a))
    scene=Scene();d=scene.d
    x=scene.initial()
    m=March(scene)
    h=[];prefix=[]
    t0=now()
    if a.skip<0:raise ValueError('skip')
    for i in range(a.warm+a.skip):
        x,r=m.step(x,dt);prefix.append(r)
        if i>=a.skip:h.append(x)
    cost=now()-t0
    del m
    rows(p/'prefix.csv',prefix)
    print('training history',len(h),cost,flush=True)
    # Fit each horizon on the prefix only, before solving even one test step.
    models={};costs={};info={}
    def lags(k):return [(j*a.n)//k-a.tail for j in range(1,k)]
    for lag in sorted(set(l for k in a.parts for l in lags(k))):
        t0=now()
        models[lag],info[lag]=train(h,lag)
        costs[lag]=now()-t0
        np.savez(p/('weights_%d.npz'%lag),**models[lag])
        print('trained lag',lag,round(costs[lag],3),flush=True)
    write(p/'train.json',dict(prefix_and_jit_s=cost,training_s=costs,logs=info))
    h=h[-5:]
    gc.collect()
    def forecast(lag):return energy_constraint(scene,h,lag,dt,models[lag],a.raw)
    def linear(lag):return energy_constraint(scene,h,lag,dt,None,a.raw)
    labels=[(t,k) for k in a.parts for t in a.types]
    data=[]
    for iteration in range(a.repeat):
        # Second and later runs reverse predictor order. Reference is never
        # passed to a predictor or used to select its features or weights.
        ref=run(scene,x,a.n,dt)
        serial=ref.sec
        print('serial',iteration,serial,flush=True)
        save_runs(p,f'ref{iteration}',ref)
        for method,k in (labels if iteration%2==0 else labels[::-1]):
            name=f'{method}{k}_{iteration}'
            trainsec=sum(costs[l] for l in lags(k)) if method=='nn' else 0.
            entry=dict(repetition=iteration,method=method,blocks=k,tail=a.tail,ref_s=serial,
                       n=a.n,dt_s=dt,train_s=trainsec,prefix_s=cost,valid=False)
            gc.collect()
            start=now()
            try:
                test=run(scene,x,a.n,dt,k,a.workers,a.ratio,a.tail,forecast={'nn':forecast,'linear':linear,'coarse':None}[method])
                t=now()
                metrics,per=audit(scene,x,test,ref)
                extra,paired=additional_checks(scene,test,ref)
                chk_s=now()-t
                ok=bool(metrics.pop('valid') and extra and max(e['out'] for e in per)<.03)
                entry.update(**metrics,**paired,valid=ok,online=test.online,sec=test.sec,
                    speed=serial/test.sec,with_train=serial/(test.sec+trainsec),audit_s=chk_s,
                    verified_speed=serial/(test.sec+serial+chk_s+trainsec),
                    from_start_speed=(cost+serial)/(cost+test.sec+trainsec),
                    seam_p=max(j['p'] for j in test.check),seam_Q=max(j['jump_heat'] for j in test.check),
                    seam_m=max(j['jump_mass'] for j in test.check),peak_concurrency=test.peak,
                    predictor_s=sum(v.get('seconds',v.get('total_s',0.)) for v in test.predict),
                    reference_active=max(v['active'] for v in ref.records))
                save_runs(p,name,test)
                rows(p/(name+'_error.csv'),per)
                if iteration==0 and a.save:
                    selected=test.s if ok else ref.s
                    selected.save(p/(name+'_accepted.npz'),scene.cfg)
                del test
            except (ValueError,ArithmeticError,RuntimeError) as exc:
                entry.update(reason=str(exc),failed_s=now()-start)
            entry['selected']=method if entry['valid'] else 'serial'
            print(name,{k:entry.get(k) for k in ('valid','speed','p','U','T','a','area','reason')},flush=True)
            write(p/(name+'.json'),entry)
            data.append(entry)
        del ref
        rows(p/f'progress_{iteration}.csv',data)
    rows(p/'results.csv',data)
    summary=[]
    for t,k in labels:
        w=[z for z in data if z['method']==t and z['blocks']==k]
        r=dict(method=t,blocks=k,passed=sum(int(z['valid']) for z in w),trials=len(w))
        if all('speed' in z for z in w):
            for key in ('speed','sec','ref_s','with_train','verified_speed','from_start_speed','train_s','predictor_s'):
                r[key]=statistics.median(v[key] for v in w)
            for key in ('a','T','U','p','area','q','out','film','history','gain','ledger','seam_m','seam_Q','vapor_flux_end','reference_active'):
                r[key]=max(v[key] for v in w)
        summary.append(r)
    rows(p/'summary.csv',summary)
    print('complete',p,flush=True)
if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--n',type=int,default=32)
    cli.add_argument('--warm',type=int,default=40)
    cli.add_argument('--skip',type=int,default=40,help='history before the training set')
    cli.add_argument('--raw',action='store_true',help='disable the coarse energy constraint')
    cli.add_argument('--parts',nargs='+',type=int,default=[2,4])
    cli.add_argument('--types',nargs='+',choices=['nn','linear','coarse'],default=['nn','linear','coarse'])
    cli.add_argument('--workers',type=int,default=4)
    cli.add_argument('--tail',type=int,default=2)
    cli.add_argument('--ns',type=float,default=7.8125)
    cli.add_argument('--repeat',type=int,default=3)
    cli.add_argument('--ratio',type=int,default=6)
    cli.add_argument('--save',action='store_true')
    experiment(cli.parse_args())
