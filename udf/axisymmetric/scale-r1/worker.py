"""One licensed Fluent session per case. Every restart uses a matched accepted pair."""
import json,sys,time,shutil,math,uuid,os
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import server as S
import records_r1 as R
from server import read,store,digest,ROOT

def run(job,stamp,c,gui):
    import b24 as B
    import seed_mesh as sm
    import meshcheck as M
    out=job/'out';out.mkdir(exist_ok=True)
    db=R.dbopen(out/'accepted.sqlite')
    m=read(job/'geometry.json');ranks=c['ranks_per_case']
    if not math.isclose(sm.SCALE_R1,m['scale']):raise ValueError('Wrong seed code')
    step0=100; lo=c['min_ns']*1e-9;hi=c['max_ns']*1e-9
    start=max(lo,c['start_ns']*1e-9*min(1,m['scale']**1.5))
    state=out/'resume.json'
    lockkeys={k:v for k,v in c.items() if k not in ['memory_reserve_GiB','disk_reserve_GiB','max_jobs','rank_budget','stagger_s']}
    block=None;retries=0
    while True:
        d=read(state) if state.exists() else dict(stamp=stamp,settings=lockkeys,head=0,watch={},epoch=0,dt=start,step=step0,t=.1,done=False)
        if d['stamp']!=stamp or d['settings']!=lockkeys:raise RuntimeError('Version or run settings changed')
        if d['done'] and not gui:return 0
        prev=job/d['case'] if 'case' in d else None
        def fingerprints(p):return [digest(p),digest(sm.paired(p))]
        if prev is not None and (not prev.resolve().is_relative_to((job/'solver').resolve()) or fingerprints(prev)!=d['pair']):
            raise RuntimeError('Mismatched restart pair')
        if block:d['dt']=min(d['dt'],block)
        cfg=read(job/'config.json')
        cfg.update(max_inner_iterations=80,solver_processes=ranks,time_step_s=d['dt'],steps=1,checkpoint_every_steps=0,
                   refinement_levels=c['levels'],enable_axis_cleanup=True)
        config=out/'active.json';store(config,cfg)
        solver=None
        try:
            solver,run,ready=B.launch_gui.open_manual(config,prev,ui_mode='gui' if gui else 'no_gui')
            if ready['effective']['ranks']!=ranks or not ready['axis_cleanup_enabled']:raise RuntimeError('Solver setup')
            if not sm.same_clock(B.native.read_clock(solver),(d['t'],d['step'])):raise RuntimeError('Wrong resume clock')
            B.setup(solver,True)
            solver.settings.solution.monitor.residual.equations['energy'].absolute_criteria.set_state(1.e-13)
            store(run/'diagnostics/r1.json',dict(stamp=stamp,settings=c,prepared=ready['status'],worker=digest(Path(__file__)),case=job.name))
            if gui:
                import psutil
                pid=int(ready['fluent_host_pid'])
                store(out/'gui.json',dict(pid=pid,created=psutil.Process(pid).create_time()))
                print('Paused for inspection. Do not mix manual and queued steps.')
                return 0
            log=run/'logs/fluent.trn';base=run/'checkpoints'
            def save(p):
                old=job/d['case'] if 'case' in d else None
                d.update(case=p.relative_to(job).as_posix(),pair=fingerprints(p))
                store(state,d)
                # Only recycle an obsolete scratch pair after the next verified pair is published.
                if old and old!=p and old.parent==base and old.name.startswith('tmp_'):
                    for item in (old,sm.paired(old)):
                        if item.is_file():item.unlink()
            def snapshot(tag):
                return B.sample(solver,base/(tag+'.cas.h5'),d['step'],B.to_ticks(d['t']))
            def adapt(p,n):
                # Publish the recovery pair BEFORE changing any grid.
                d['pending']=True
                save(p)
                after=M.adapt(B,solver,p,run/('amr_'+str(n)),c,d['t'],d['step'])
                d['pending']=False
                if after:
                    d['epoch']+=1
                    d['dt']=min(start,d['dt'])
                    save(after)
                    store(out/f"mesh_{d['epoch']}_{run.name}.json",dict(step=d['step'],case=d['case']))
                else:save(p)
                return after
            if prev is None:
                p=Path(ready['seeded_case'])
                store(out/'seed.json',dict(case=p.relative_to(job).as_posix(),step=step0,t=.1))
                initial=M.metrics(p)
                if abs(initial['Vg']*1e9/m['seed_mm3']-1)>.005:raise RuntimeError('Seed volume mismatch')
                store(out/'initial_metrics.json',initial)
                adapt(p,0)
            elif d.get('pending'):
                adapt(prev,d['step']-step0)
            while not d['done']:
                if (ROOT/'PAUSE').exists() or shutil.disk_usage(out).free<c['disk_reserve_GiB']*2**30:
                    save(snapshot('paused'));return 75
                dt=d['dt'];offset=log.stat().st_size
                info,watch=B.segment(solver,log,1,dt)
                if info['co_source']>.9:raise B.Reject('Source Co exceeds retry criterion')
                with log.open('rb') as f:
                    f.seek(offset);text=f.read().decode('utf8','replace')
                row,raw=R.parse(B,run,text,info,watch,m,ranks,d['epoch'])
                n=row['step']-step0
                if n<=0 or row['step']!=d['step']+1:raise RuntimeError('Discontinuous step')
                d.update(t=row['t'],step=row['step'])
                R.event(d['watch'],row)
                d['dt']=B.next_dt(info,dt,lo,hi)
                if block is not None and d['step']<retry_step:d['dt']=min(d['dt'],block)
                else:block=None
                td=d['watch'].get('td')
                if td and d['t']>=td+c['post_ms']*.001:d.update(done=True,status='observed')
                elif row['age_ms']>=c['window_ms']:d.update(done=True,status='partial_tail' if td else 'right_censored')
                field=n%c['field_every']==0
                check=n%c['checkpoint_every']==0
                probe=n%c['probe_every']==0 and not d['done']
                need=field or check or probe or n%c['rollback_every']==0 or d['done']
                if need:
                    p=snapshot(('archive_' if check or d['done'] else 'tmp_')+str(n))
                    if field or d['done']:
                        field_path=run/'fields'/f'f_{n}.npz'
                        M.export(p,field_path)
                        row['field']=field_path.relative_to(job).as_posix()
                    if check or d['done']:row['archive']=p.relative_to(job).as_posix()
                d['head']=R.append(db,d['head'],row,raw)
                if need:
                    if probe:
                        # Only retain probe CFFs when refining, archiving or updating rollback.
                        from follow_interface import measure_interface
                        metric=measure_interface(p,levels=c['levels'],buffer_layers=c['buffer'])
                        with (run/'diagnostics/coverage.jsonl').open('a') as f:
                            f.write(json.dumps(dict(step=row['step'],coverage=metric))+'\n')
                        if metric['candidate_cells']:
                            adapt(p,n)
                        elif check or n%c['rollback_every']==0:save(p)
                        else:
                            for scratch in [p,sm.paired(p)]:
                                if scratch.parent==base and scratch.name.startswith('tmp_'):scratch.unlink()
                    else:save(p)
                if n==1 or n%10==0 or d['done']:
                    store(out/'progress.json',dict(step=row['step'],dt_s=dt,age_ms=row['age_ms'],
                                pmin_Pa=row['p_min'],pit_mm3=row['pit_mm3'],epoch=d['epoch'],done=d['done']))
                    print('ACCEPTED',job.name,n,'age_ms',row['age_ms'],'dt_ns',dt*1e9,'epoch',d['epoch'],'pit_mm3',row['pit_mm3'],flush=True)
            return 0
        except B.Reject as exc:
            retries+=1
            retry_step=d['step']+1
            block=min(d['dt'],block or d['dt'])/2
            print('REJECT',retry_step,repr(exc),'rollback next dt bound',block,flush=True)
            if block<lo or retries>12:raise
        finally:
            if solver is not None and not gui:solver.exit(timeout=20,timeout_force=True,wait=12)

if __name__=='__main__':
    job=ROOT/'cases'/sys.argv[1]
    if job.name not in S.IDS or job.resolve()!=Path.cwd().resolve():raise ValueError('Case working directory')
    sys.path.insert(0,str(job))
    c=read(ROOT/'queue.json');S.validate(c)
    if digest(ROOT/'queue.json')!=sys.argv[3]:raise RuntimeError('Queue settings changed during dispatch')
    with S.exclusive(job/'job.lock'):
        stamp=S.gate(job)
        if stamp!=sys.argv[2]:raise RuntimeError('Changed input')
        sys.exit(run(job,stamp,c,'--gui' in sys.argv))
