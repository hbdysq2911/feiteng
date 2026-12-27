"""Shared-prefix pipelined time windows. Only a verified trajectory can become a checkpoint."""
from advance5 import *
from check5 import make_folder,rows,write,short
from remesh5 import adapt
import argparse,time,threading,tempfile,traceback,math,gc
from concurrent.futures import ThreadPoolExecutor
def norm(x):return float(np.linalg.norm(x))
def rel(x,y):return norm(x-y)/max(norm(y),1.e-30)
FLAGS=('state','wet_count','sweeps','generation','dried','rewet_count')
def observe(s):
    f=s.wall
    return NS(a=s.a,T=s.T,U=s.U,p=s.p,q=s.q,out=s.out,delta=f.delta.copy(),flags=np.array([getattr(f,k) for k in FLAGS]))
def compare(d,x,y,a0):
    return dict(a=maxabs(x.a-y.a),T=maxabs(x.T-y.T),U=rel(x.U,y.U),p=rel(x.p,y.p),
                q=rel(x.q,y.q),out=rel(x.out,y.out),film=maxabs(x.delta-y.delta),
                history=int(np.sum(x.flags!=y.flags)),area=(d.area@abs(x.a-y.a))/max(1e-25,abs(d.area@(y.a-a0))))
def verdict(v):
    return bool(all(np.isfinite(x) for x in v.values()) and v['a']<.01 and v['T']<.1 and v['p']<.05 and
                v['U']<.03 and v['q']<.03 and v['film']<1e-8 and not v['history'] and v['area']<.01)
def prefix_times(n,k,ratio,tail,lead=0):
    if not (1<=k<=n and ratio>=2 and tail>=1):raise ValueError('bad schedule')
    b=[(j*n)//k for j in range(k+1)]
    if k==2 and lead:
        if not 0<b[1]+lead<n: raise ValueError("two-slice boundary outside window")
        b[1]+=lead
    # The prefix advances to a shared set of anchors. At least one fine step
    # precedes every seam unless the branch integrates from the exact initial state.
    return [(i,j,max(0,(i-tail)//ratio)*ratio) for i,j in zip(b,b[1:])]

def run(sc,start,n,dt,k=1,workers=1,ratio=6,tail=2,reuse=False,lead=0,forecast=None,keep_tail=0):
    plan=prefix_times(n,k,ratio,tail,lead)
    if forecast is not None:
        plan=[(i,j,max(i-tail,0)) for i,j,r in plan]
    held=[None]*keep_tail
    local=threading.local()
    if workers<1:raise ValueError('workers')
    t0=now();clock=[];guard=threading.Lock()
    rec=[None]*n;fields=[None]*n;entries={};snap={};predict=[]
    # Every branch owns matrix values, preconditioners, film and flux history.
    def block(chunk,anchor):
        i,j,r=chunk
        tid=threading.get_ident()
        tick=now()
        s=anchor.fork()
        m=March(sc)
        # Only a numerical preconditioner, private to this worker and window.
        # Always rebuild A and check the current residual in graph.Solver.
        reused=reuse and getattr(local,"lu",None) is not None
        if reused:m.PS.lu=local.lu
        for z in range(r,i):
            s,_=m.step(s,dt)
        if i:
            entries[i]=observe(s)
            snap[i]=s.fork()
        for z in range(i,j):
            s,rec[z]=m.step(s,dt)
            fields[z]=observe(s)
            if z>=n-keep_tail:
                held[z-(n-keep_tail)]=s.fork()
                held[z-(n-keep_tail)].wall.step=start.wall.step+z+1
        if reuse:local.lu=m.PS.lu
        stop=now()
        with guard:clock.append(dict(i=i,j=j,anchor=r,work=j-r,incoming_lu=int(reused),thread=tid,start=tick-t0,end=stop-t0))
        return s.fork()
    if k==1:
        result=block(plan[0],start)
    else:
        if workers<2:raise ValueError('need >=2 workers')
        # One coordinator advances the prefix, switches to final block when ready.
        with ThreadPoolExecutor(max_workers=min(k,workers)-1) as pool:
            prefix=start.fork()
            cm=March(sc); cursor=0; jobs=[]
            for chunk in plan:
                target=chunk[2]
                if forecast is not None and target>0:
                    t1=now()
                    prefix,record=forecast(target)
                    predict.append(dict(target=target,seconds=now()-t1,**record))
                    cursor=target
                while cursor<target:
                    prefix,rr=cm.step(prefix,dt*ratio)
                    predict.append(rr)
                    cursor+=ratio
                if chunk==plan[-1]:
                    if reuse:local.lu=cm.PS.lu
                    del cm
                    result=block(chunk,prefix)
                else:
                    jobs.append(pool.submit(block,chunk,prefix.fork()))
            for fut in jobs:fut.result()
    result.wall.step=start.wall.step+n
    compute=now()-t0
    # Only the produced slice values enter the seam checks. No reference state
    # is used to initialize any part of the prediction or time propagation.
    check=[]
    for i in sorted(entries):
        x=entries[i];y=fields[i-1];d=sc.d
        e=compare(d,x,y,start.a)
        e['jump_heat']=abs((d.cap(x.a)*x.T-d.cap(y.a)*y.T).sum())/(dt*i*d.heat.sum())
        e['jump_mass']=V*abs(d.area@(x.a-y.a))/max(1.e-30,dt*abs(sum(b['macro']+b['ml'] for b in rec[:i])))
        e['time_error']=abs((snap[i].wall.age-start.wall.age)-i*dt)
        e['ok']=verdict(e) and max(e['jump_heat'],e['jump_mass'])<.01 and e['time_error']<1.e-15
        check.append(dict(i=i,**e))
    if not all(abs(b['time']-start.wall.age-(j+1)*dt)<1.e-15 for j,b in enumerate(rec)):
        raise RuntimeError('slice time mismatch')
    stop=now()
    # The B path has its own internal step count. Keep the real physical time.
    peak=max(sum(c['start']<=x['start']<c['end'] for c in clock) for x in clock)
    return NS(s=result,tail_history=held,records=rec,fields=fields,check=check,clock=sorted(clock,key=lambda u:u['i']),
              steps=sum(c['work'] for c in clock)+len(predict),predict=predict,
              compute=compute,sec=stop-t0,peak=peak,online=all(c['ok'] for c in check))

def audit(sc,start,a,b):
    err=[dict(i=k+1,**compare(sc.d,x,y,start.a)) for k,(x,y) in enumerate(zip(a.fields,b.fields))]
    peak={key:max(z[key] for z in err) for key in err[0] if key!='i'}
    bad=max(err,key=lambda v:v['p'])['i']
    d=sc.d
    net=lambda z:d.area@(z.s.a-start.a)
    gain=abs(net(a)-net(b))/max(1.e-25,abs(net(b)))
    ledger=0.
    for field in ('left','right','ml'):
        x,y=[sum(step[field]*step['dt'] for step in traj.records) for traj in (a,b)]
        ledger=max(ledger,abs(x-y)/max(abs(y),1.e-30))
    ok=a.online and verdict(peak) and max(gain,ledger)<.01
    return dict(valid=bool(ok),worst=bad,gain=gain,ledger=ledger,**peak),err
def save_runs(p,tag,r):
    rows(p/(tag+'_steps.csv'),r.records)
    rows(p/(tag+'_jobs.csv'),r.clock)
    if r.check:rows(p/(tag+'_seams.csv'),r.check)
    if r.predict:rows(p/(tag+'_prefix.csv'),r.predict)
def study(sc,x,p,n,dt,variants,workers,round_id=0,save=False,reuse=False,lead=0):
    print('Starting',p,n,len(variants),flush=True)
    start=now();short(sc,x,2,dt);warm=now()-start
    ref=run(sc,x,n,dt)
    save_runs(p,'serial',ref)
    print('serial',round(ref.sec,3),'warm',round(warm,3),flush=True)
    if save:ref.s.save(p/'serial_final.npz',sc.cfg)
    totals=[]
    for k,ratio,tail in variants:
        tag=f's{k}r{ratio}t{tail}'
        info=dict(tag=tag,n=n,ncell=sc.d.N,dt=dt,k=k,workers=min(workers,k),ratio=ratio,tail=tail,reuse=reuse,lead=lead if k==2 else 0,serial=ref.sec)
        tic=now()
        try:
            test=run(sc,x,n,dt,k,workers,ratio,tail,reuse,lead)
            e,err=audit(sc,x,test,ref)
            info.update(e,online=test.online,wall=test.sec,compute=test.compute,extra=test.steps-n,peak_blocks=test.peak,
                    prefix=len(test.predict),speed=ref.sec/test.sec,worst_seam_p=max(v['p'] for v in test.check))
            save_runs(p,tag,test);rows(p/(tag+'_errors.csv'),err)
            if save and info['valid']:test.s.save(p/(tag+'_final.npz'),sc.cfg)
            print(tag,round(info['wall'],3),round(info['speed'],3),info['valid'],'max p,T,a,U',*(round(e[n],6) for n in ['p','T','a','U']),flush=True)
            del test
        except (ArithmeticError,ValueError,RuntimeError) as exc:
            info.update(valid=False,rejected=str(exc),elapsed=now()-tic)
            traceback.print_exc()
        totals.append(info)
        write(p/(tag+'.json'),info)
        gc.collect()
    rows(p/'comparison.csv',totals)
    return totals
def main():
    cli=argparse.ArgumentParser()
    cli.add_argument('--n',type=int,default=48)
    cli.add_argument('--ns',type=float,default=7.8125)
    cli.add_argument('--workers',type=int,default=4)
    cli.add_argument('--splits',nargs='+',default=['2:6:2','4:6:2','8:6:2','16:6:2'])
    cli.add_argument('--thermal',choices=['native'],default='native')
    cli.add_argument('--amr',action='store_true')
    cli.add_argument('--start',type=int,default=0)
    cli.add_argument('--dynamic',action='store_true')
    cli.add_argument('--save',action='store_true')
    cli.add_argument('--reuse',action='store_true',help='worker-local pressure preconditioner reuse')
    cli.add_argument('--lead',type=int,default=0,help='shift only the two-slice seam by this many ticks')
    cli.add_argument('--theta',type=float,default=90.)
    cli.add_argument('--film',choices=['b24'],default='b24')
    a=cli.parse_args()
    if not __debug__ or not (0<a.ns<1000 and a.workers>0 and a.n>0 and a.start>=0):raise ValueError('settings')
    p=make_folder('amr_pint' if a.amr else 'fixed_pint')
    write(p/'settings.json',vars(a));dt=a.ns*1e-9
    sc=Scene(cfg=Config(theta_deg=a.theta,dynamic=a.dynamic,film=a.film));x=sc.initial()
    if a.start:x,r=short(sc,x,a.start,dt);rows(p/'before.csv',r)
    if a.amr:
        t=now()
        sc,x,mp,info=adapt(sc,x,p/'adapted.npz',thermal=a.thermal)
        info['total_s']=now()-t
        write(p/'remap.json',info);del mp
    study(sc,x,p,a.n,dt,[tuple(map(int,q.split(':'))) for q in a.splits],a.workers,save=a.save,reuse=a.reuse,lead=a.lead)
if __name__=='__main__':main()
