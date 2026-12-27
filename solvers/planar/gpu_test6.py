"""GPU heat solves in a real transient run. The matrix is rebuilt for each step.
A failed GPU solve terminates the trial so CPU fallbacks are never counted as GPU time."""
from time5 import *
from gpu5 import GPUHeat
from gpu5.ell import ELLHeat
from contextlib import nullcontext
def trial(sc,x,n,engine):
    t=now()
    log=[]
    class Thermal:
        def __init__(self,*args):self.log=log
        def solve(self,A,b):
            result=engine.solve(A,b)
            if not engine.last['accepted']:raise ArithmeticError('GPU heat solve rejected')
            log.append(dict(engine.last))
            return result
    m=March(sc,heat=Thermal if engine else None)
    history=[];s=x.fork();fields=[]
    for i in range(n):
        s,v=m.step(s,HSTEP)
        history.append(v);fields.append(observe(s))
    return NS(s=s,fields=fields,records=history,online=True,sec=now()-t,diag=log)
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--steps',type=int,default=12)
    ap.add_argument('--repeat',type=int,default=2)
    ap.add_argument('--amr',action='store_true')
    a=ap.parse_args()
    out=make_folder('cuda')
    sc=Scene()
    x=sc.initial()
    if a.amr:
        x,_=short(sc,x,8)
        sc,x,_,info=adapt(sc,x,out/'grid.npz',thermal='native')
        write(out/'remap.json',info)
    write(out/'args.json',vars(a))
    short(sc,x,2)
    summary=[]
    # Independent contexts for the two formats. Reverse the run order on alternate trials.
    layout=dict(cpu=None,csr=GPUHeat,ell=ELLHeat)
    for rep in range(a.repeat):
        data={}
        for mode in (list(layout) if not rep%2 else list(layout)[::-1]):
            ts=now()
            with (layout[mode]() if layout[mode] else nullcontext()) as engine:
                result=trial(sc,x,a.steps,engine)
            result.full=now()-ts
            print(rep,mode,round(result.full,3),flush=True)
            rows(out/f'{mode}_{rep}.csv',result.records)
            if result.diag:rows(out/f'{mode}_{rep}_heat.csv',result.diag)
            data[mode]=result
        for mode in layout:
            z=data[mode]
            ev,details=audit(sc,x,z,data['cpu'])
            rows(out/f'{mode}_{rep}_errors.csv',details)
            summary.append(dict(rep=rep,mode=mode,steps=a.steps,grid=sc.d.N,solve_s=z.sec,with_context_s=z.full,
                                heat_s=sum(v['heat_s'] for v in z.records),speed=data['cpu'].full/z.full,**ev))
            print(mode,summary[-1]['speed'],ev['valid'],ev['T'],ev['p'],flush=True)
        del data
        rows(out/f'summary_{rep}.csv',summary[-3:])
    rows(out/'summary.csv',summary)
if __name__=='__main__':main()
