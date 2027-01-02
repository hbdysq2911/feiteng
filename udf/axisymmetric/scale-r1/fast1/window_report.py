"""Read-only rolling throughput and step breakdown for Axis8 Fast1. No Fluent connection."""
from pathlib import Path
import collections,json,math,sys,os,time
root=Path(__file__).resolve().parent
def sample(p,window=500):
    if not p.exists():return None
    with p.open('rb') as f:
        size=f.seek(0,2)
        f.seek(max(0,size-4*1024*1024))
        if size>4*1024*1024:f.readline()
        raw=f.readlines()
    steps=[]
    for r in reversed(raw):
        if not r.endswith(b'\n'):continue
        q=json.loads(r)
        if steps and (steps[-1]['step']!=q['step']+1 or q['unix']>=steps[-1]['unix']
                or abs(steps[-1]['age_ms']-q['age_ms']-steps[-1]['dt_ns']*1e-6)>2e-8):break
        steps.append(q)
        if len(steps)>=window+1:break
    if len(steps)<2:return None
    left=steps.pop()
    n=len(steps);right=steps[0];elapsed=right['unix']-left['unix'];age=right['age_ms']-left['age_ms']
    if elapsed<=0 or age<=0:raise ValueError('invalid clock')
    dt=age*1e6/n
    solver=sum(q['solve_s'] for q in steps)
    inside=sum(q['step_s'] for q in steps)
    probes=[q for q in steps if q['probe']]
    extra=sum(q['step_s']-q['solve_s'] for q in probes)
    return dict(n=n,step=right['step'],age_ms=right['age_ms'],avg_dt_ns=dt,wall=elapsed,days_ms=elapsed/age/86400,
            solve_step=solver/n,control_io_step=(inside-solver-extra)/n,probe_extra_step=extra/n,probes=len(probes),
            other_step=(elapsed-inside)/n,wall_step=elapsed/n,days20=elapsed/age/86400*20,
            time=right['unix'],avg_ns_per_second=age*1e6/elapsed)
def display():
    print('Axis8 Fast1 | Recent contiguous data. Server wall intervals. No solver commands.')
    print('case    step   N  dt(ns) solve   ctrl  probe   gap   s/step  ns/s    20ms(d)   AMR checks')
    for job in sorted((root/'cases').glob('A????')):
        try:q=sample(job/'out/timing_fix1.jsonl')
        except Exception as exc:print(job.name,str(exc));continue
        if not q:print(job.name,'waiting for a second completed step');continue
        suffix='stale' if time.time()-q['time']>900 else 'short' if q['n']<100 else ''
        print((job.name+' {step:6} {n:3} {avg_dt_ns:6.1f} {solve_step:5.2f} {control_io_step:6.2f} {probe_extra_step:6.2f} {other_step:5.2f} {wall_step:7.2f} {avg_ns_per_second:6.1f} {days20:9.2f} {probes:6} '+suffix).format(**q))
    print('s/step = solver + non-probe controls and output + non-solver probe-step time + gap.')
    print('Last 500 consecutive steps. A rollback resets the sample. Pauses can affect the gap.')
    print('20ms(d) = projection for 20 ms of growth, not a prediction of detachment age.')
    print('24h for 20ms requires 231.48 ns/s. Use Axis8_ETA.cmd for longer wall sampling.')
if __name__=='__main__':
    try:
        while True:
            if sys.stdout.isatty():os.system('cls' if os.name=='nt' else 'clear')
            display()
            if '--once' in sys.argv:break
            time.sleep(15)
    except KeyboardInterrupt:pass
