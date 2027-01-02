"""One licensed Fluent session per case. Every restart uses a matched accepted pair."""
import json,sys,time,shutil,math,uuid,os
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import r1_retry,seed_fix1
from fast_transport import install
import server as S
import records_r1 as R
from server import read,store,digest,ROOT

def run(job,stamp,c,gui):
    import b24 as B
    import seed_mesh as sm
    import meshcheck as M
    urf=c.get('temperature_urf',0.5)
    if urf not in (0.5,0.9):raise ValueError('Unverified temperature relaxation')
    if not gui:install(B,sm)
    if urf==0.9:
        standard_setup=B.setup
        def configure(s,fast):
            standard_setup(s,fast)
            obj=s.settings.solution.controls.under_relaxation['temperature']
            obj.set_state(urf)
            if abs(obj.get_state()-urf)>1e-12:raise RuntimeError('Temperature solver relaxation not applied')
        B.setup=configure
    print('Axis8 Fast1 temperature URF =',urf,flush=True)
    out=job/'out';out.mkdir(exist_ok=True)
    path=out/'accepted.sqlite'
    pointer=out/'resume.json'
    if pointer.exists() and read(pointer).get('head') and not path.is_file():
        raise RuntimeError('The accepted database is missing; restore the complete out directory together with solver/runs')
    db=R.dbopen(path)
    m=read(job/'geometry.json');ranks=c['ranks_per_case']
    if not math.isclose(sm.SCALE_R1,m['scale']):raise ValueError('Wrong seed code')
    step0=100; lo=c['min_ns']*1e-9;hi=c['max_ns']*1e-9
    start=max(lo,c['start_ns']*1e-9*min(1,m['scale']**1.5))
    state=out/'resume.json'
    lockkeys={k:v for k,v in c.items() if k not in ['memory_reserve_GiB','disk_reserve_GiB','max_jobs','rank_budget','stagger_s']}
    guard=r1_retry.Guard(lo,out/'retry_fix1.json',read,store,stamp)
    started=time.monotonic()
    while True:
        d=read(state) if state.exists() else dict(stamp=stamp,settings=lockkeys,head=0,watch={},epoch=0,dt=start,step=step0,t=.1,done=False)
        if d['stamp']!=stamp or d['settings']!=lockkeys:raise RuntimeError('Version or run settings changed')
        if d['done'] and not gui:return 0
        prev=job/d['case'] if 'case' in d else None
        def fingerprints(p):return [digest(p),digest(sm.paired(p))]
        if prev is not None and (not prev.resolve().is_relative_to((job/'solver').resolve()) or fingerprints(prev)!=d['pair']):
            raise RuntimeError('Mismatched restart pair')
        if d.get('head'):
            head=db.execute('SELECT step,metrics FROM history WHERE id=?',(d['head'],)).fetchone()
            if not head or head[0]!=d['step'] or abs(json.loads(head[1])['t']-d['t'])>2e-12:
                raise RuntimeError('Wrong accepted SQLite head, keep case, data and out together')
        guard.committed(d['t'])
        d['dt']=guard.dt(d['t'],d['dt'])
        if (not gui and prev and d['step']==step0 and d['head']==0 and not d.get('initial_grid_fix1')
                and abs(d['t']-.100)<2.e-12):
            backup=out/'r1_growth_zero.json'
            if not backup.exists():store(backup,read(state))
            print('R1 growth-zero only. Preserving original pair and seeding on the refined grid.',flush=True)
            prev=None
            d.update(epoch=0,pending=False,watch={})
        cfg=read(job/'config.json')
        cfg.update(max_inner_iterations=80,solver_processes=ranks,time_step_s=d['dt'],steps=1,checkpoint_every_steps=0,
                   refinement_levels=c['levels'],enable_axis_cleanup=True)
        config=out/'active.json';store(config,cfg)
        solver=None
        try:
            import contextlib
            with (seed_fix1.prepared_grid(sm,c) if prev is None else contextlib.nullcontext()):
                solver,run,ready=B.launch_gui.open_manual(config,prev,ui_mode='gui' if gui else 'no_gui')
            if ready['effective']['ranks']!=ranks or not ready['axis_cleanup_enabled']:raise RuntimeError('Solver setup')
            if not sm.same_clock(B.native.read_clock(solver),(d['t'],d['step'])):raise RuntimeError('Wrong resume clock')
            B.setup(solver,True)
            solver.settings.solution.monitor.residual.equations['energy'].absolute_criteria.set_state(1.e-13)
            store(run/'diagnostics/r1.json',dict(stamp=stamp,settings=c,prepared=ready['status'],worker=digest(Path(__file__)),case=job.name,
                            transport=digest(Path(__file__).with_name('fast_transport.py')),
                            amr=digest(Path(__file__).with_name('fast_amr.py')),edition='Fast1',automated=not gui,
                            retry=digest(Path(r1_retry.__file__)),seed=digest(Path(seed_fix1.__file__)),
                            initial_grid_fix1=prev is None or bool(d.get('initial_grid_fix1'))))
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
                guard.committed(d['t'])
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
                receipt=read(run/'diagnostics/initial_grid_fix1.json')
                if initial['active']>c['max_cells'] or not receipt['grid']:raise RuntimeError('Missing initial grid')
                d.update(epoch=1,initial_grid_fix1=True,pending=False)
                save(p)
                store(out/f"mesh_1_{run.name}.json",dict(step=step0,case=d['case'],initial_grid_fix1=True))
            elif d.get('pending'):
                adapt(prev,d['step']-step0)
            while not d['done']:
                if (ROOT/'PAUSE').exists() or shutil.disk_usage(out).free<c['disk_reserve_GiB']*2**30:
                    save(snapshot('paused'));return 75
                start_clock=time.monotonic()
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
                d['dt']=guard.dt(d['t'],d['dt'])
                td=d['watch'].get('td')
                if td and d['t']>=td+c['post_ms']*.001:d.update(done=True,status='observed')
                elif row['age_ms']>=c['window_ms']:d.update(done=True,status='partial_tail' if td else 'right_censored')
                field=n%c['field_every']==0
                check=n%c['checkpoint_every']==0
                probe=n%c['probe_every']==0 and not d['done']
                need=field or check or probe or n%c['rollback_every']==0 or d['done']
                need=need or bool(guard.cap and r1_retry.ticks(d['t'])>=guard.until)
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
                        # Publish the already written probe even if no refinement was necessary.
                        from follow_interface import measure_interface
                        metric=measure_interface(p,levels=c['levels'],buffer_layers=c['buffer'])
                        with (run/'diagnostics/coverage.jsonl').open('a') as f:
                            f.write(json.dumps(dict(step=row['step'],coverage=metric))+'\n')
                        if metric['candidate_cells']:
                            adapt(p,n)
                        else:save(p)
                    else:save(p)
                timing={'unix':time.time(),'elapsed_s':time.monotonic()-started,'step':row['step'],'age_ms':row['age_ms'],
                        'epoch':d['epoch'],'dt_ns':dt*1e9,'solve_s':info['solve_s'],'step_s':time.monotonic()-start_clock,
                        'head':d['head'],'probe':probe,'saved':need,'pmin':info['p_min'],'co':info['co_source']}
                with (out/'timing_fix1.jsonl').open('a',encoding='utf8') as perf:
                    perf.write(json.dumps(timing,allow_nan=False)+'\n')
                if n==1 or n%10==0 or d['done']:
                    store(out/'progress.json',dict(step=row['step'],dt_s=dt,age_ms=row['age_ms'],
                                pmin_Pa=row['p_min'],pit_mm3=row['pit_mm3'],epoch=d['epoch'],done=d['done']))
                    print('ACCEPTED',job.name,n,'age_ms',row['age_ms'],'dt_ns',dt*1e9,'epoch',d['epoch'],'pit_mm3',row['pit_mm3'],flush=True)
            return 0
        except B.Reject as exc:
            print('REJECT',d['step']+1,repr(exc),'dt ns',dt*1e9,'time',d['t'],flush=True)
            with log.open('rb') as f:
                f.seek(offset);tail=f.read().decode('utf8','replace').splitlines()
            for line in [q for q in tail if '[PM-FAST FIELD' in q][:3]:
                print(line[:700],flush=True)
            for line in [q for q in tail if any(key in q for key in ('UNCONVERGED','Error at Node','[PM-P rank','floating point','Divergence'))][:4]:
                print(line[:450],flush=True)
            cap=guard.reject(d['t'],dt,exc)
            print('RESTORE retry bound ns',cap*1e9,'through time',guard.until*1e-12,'rejects',guard.failures,flush=True)
        finally:
            if solver is not None and not gui:
                solver.exit(timeout=20,timeout_force=True,wait=12)

if __name__=='__main__':
    job=ROOT/'cases'/sys.argv[1]
    if job.name not in S.IDS or job.resolve()!=Path.cwd().resolve():raise ValueError('Case working directory')
    sys.path.insert(0,str(job))
    c=read(ROOT/'queue.json');S.validate(c)
    if digest(ROOT/'queue.json')!=sys.argv[3]:raise RuntimeError('Queue settings changed during dispatch')
    with S.exclusive(job/'job.lock'):
        stamp=S.gate(job)
        if stamp!=sys.argv[2]:raise RuntimeError('Changed input')
        try:sys.exit(run(job,stamp,c,'--gui' in sys.argv))
        except r1_retry.Exhausted:
            import traceback
            traceback.print_exc()
            sys.exit(76)
