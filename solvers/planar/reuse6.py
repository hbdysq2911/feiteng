"""Fixed-model causal rollout. All predictions finish before the independent serial audit starts."""
from neural6 import *
def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--windows',type=int,default=3,choices=range(1,9))
    cli.add_argument('--guard',action='store_true',help='on peak pressure jumps, replay pending windows from the last exact boundary')
    args=cli.parse_args()
    windows=args.windows
    if not __debug__:raise ValueError("do not disable checks")
    sc=Scene();x=sc.initial();m=March(sc)
    p=make_folder('frozen')
    hist=[];dt=7.8125*1e-9
    t0=now()
    for j in range(40):
        x,r=m.step(x,dt);hist.append(x)
    ts=now()
    weights,metadata=train(hist,14)
    cost=now()-ts
    np.savez(p/'lag14.npz',**weights);write(p/'train.json',metadata)
    hist=hist[-5:]
    for j in range(40,112):
        x,r=m.step(x,dt);hist=hist[-4:]+[x]
    prefix_s=now()-t0-cost
    del m
    gc.collect()
    initial=x.fork()
    candidate=[]
    anchored=0;last_exact=initial;alerts=[]
    print('trained',cost,'prefix',prefix_s,flush=True)
    for w in range(windows):
        t=now()
        # No teacher forcing. Only the five most recent accepted candidates
        # on the *predicted* trajectory may enter the next neural forecast.
        note='ok'
        try:
            z=run(sc,x,32,dt,2,2,tail=2,forecast=lambda l:energy_constraint(sc,hist,l,dt,weights,False),keep_tail=5)
            if not z.online:raise ArithmeticError('seam')
            if any(r['born'] or r['active'] or r['dry'] or r['rewet'] for r in z.records):
                raise ArithmeticError('outside film-free regime')
            if args.guard:
                peaks=np.array([maxabs(x.p)]+[r['pressure'] for r in z.records])
                large=np.flatnonzero(np.abs(np.diff(peaks))>.25*np.maximum(peaks[:-1],1.e-8))
                if len(large):
                    raise ArithmeticError('peak pressure change >25% at step '+str(z.records[large[0]]['step']))
        except (ArithmeticError,ValueError,RuntimeError) as exc:
            note=str(exc)
            if args.guard:
                alerts.append(dict(window=w,first=anchored,reason=note))
                x=last_exact
                for j in range(anchored,w):
                    redo=run(sc,x,32,dt,keep_tail=5)
                    redo.note='serial replay on later rejection'
                    # Execution of the redo is charged to the triggering window.
                    redo.online_s=candidate[j].online_s
                    redo.tail_history=[]
                    x=redo.s;candidate[j]=redo
            z=run(sc,x,32,dt,keep_tail=5)
            if args.guard:anchored=w+1;last_exact=z.s
        x=z.s;hist=z.tail_history
        z.online_s=now()-t
        z.note=note
        print('online',w,note,z.online_s,flush=True)
        z.tail_history=[]
        candidate.append(z)
    for j,trajectory in enumerate(candidate):save_runs(p,'candidate%d'%j,trajectory)
    # Independent serial trajectory. No overwriting or reinitialization of candidates.
    result=[];start=initial
    for i,c in enumerate(candidate):
        ref=run(sc,start,32,dt,keep_tail=5)
        t=now()
        met,detail=audit(sc,start,c,ref)
        ok,extra=additional_checks(sc,c,ref)
        met['valid']=bool(met['valid'] and ok and met['out']<.03)
        result.append(dict(window=i,selection='nn' if c.note=='ok' else 'fallback',note=c.note,
              audit_s=now()-t,ref_s=ref.sec,experiment_s=c.online_s,**met,**extra))
        save_runs(p,'serial%d'%i,ref)
        rows(p/f'error{i}.csv',detail)
        start=ref.s
        del ref
        candidate[i]=None
    rows(p/'windows.csv',result)
    online=sum(r['experiment_s'] for r in result)
    base=sum(r['ref_s'] for r in result)
    chk=sum(r['audit_s'] for r in result)
    ok=all(r['valid'] for r in result)
    safe=x if ok else start
    safe.save(p/'audited.npz',sc.cfg)
    info=dict(guard=args.guard,alerts=alerts,train_s=cost,prefix_s=prefix_s,first=113,last=112+32*windows,n=32*windows,serial_s=base,prediction_s=online,
         audit_s=chk,speed=base/online,train_included=base/(online+cost),
         prefix_and_train_included=(prefix_s+base)/(prefix_s+cost+online),
         full_audit=base/(cost+base+online+chk),passed=ok,
         fallbacks=sum(r['selection']=='fallback' for r in result),saved='candidate' if ok else 'serial')
    print(info,flush=True);write(p/'summary.json',info)
if __name__=='__main__':main()
