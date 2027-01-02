"""Parallel sweep coordinator. No external Python packages are needed for --plan."""
import argparse,contextlib,csv,hashlib,json,os,shutil,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent
IDS=['A1000','A0250','A1500','A0375','A1250','A0500','A0625','A0750']
def read(p): return json.loads(p.read_text('utf-8-sig'))
def store(p,val):
    p.parent.mkdir(exist_ok=True,parents=True)
    tmp=p.with_suffix('.next')
    tmp.write_text(json.dumps(val,allow_nan=False,indent=2),'utf8')
    os.replace(tmp,p)
def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for part in iter(lambda:f.read(1024**2),b''):h.update(part)
    return h.hexdigest()
def validate(c):
    if c.get('temperature_urf',0.5) not in (0.5,0.9):raise ValueError('temperature_urf must be 0.5 or 0.9')
    for k in ('rank_budget','ranks_per_case','max_jobs','field_every','checkpoint_every','probe_every','max_cells','rollback_every'):
        if type(c[k])!=int or c[k]<1:raise ValueError(k)
    if not c['ranks_per_case']<=c['rank_budget']<=64:raise ValueError('Invalid rank budget')
    if c['checkpoint_every']!=1000 or c['field_every']!=100 or c['max_cells']>200000:raise ValueError('R1 output or memory settings')
    if not 0<c['min_ns']<=c['start_ns']<=c['max_ns'] or not 0<c['post_ms']<c['window_ms']:raise ValueError('Invalid time settings')
    if c['levels'] not in [2,3] or c['buffer'] not in range(1,9):raise ValueError('AMR parameters')
    if not 0<=c['stagger_s'] or min(c['memory_reserve_GiB'],c['disk_reserve_GiB'])<=0:raise ValueError('Resource parameters')
    return min(len(IDS),c['max_jobs'],c['rank_budget']//c['ranks_per_case'])
def gate(job):
    geo=read(job/'geometry.json')
    if geo['id']!=job.name or int(round(1000*geo['scale']))!=int(job.name[1:]):raise ValueError('Geometry mismatch')
    cert=read(job/'preheat_verified.json')
    if cert['id']!=job.name or cert['four_state_checks'] is not True or cert['short_run_passed'] is not True:
        raise ValueError('Unqualified '+job.name)
    for key,val in [('heat_flux_W_m2',50000),('time_s',.100),('reset_K',378.15),('initial_Cu_K',378.15)]:
        if abs(cert[key]-val)>1e-9 or not (0<cert[key]<1e6):raise ValueError(key)
    required={'geometry.json','section.geo','solver/inputs/preheat.cas.h5','solver/inputs/preheat.dat.h5',
              'solver/seed_mesh.py','solver/udf/source/departure_watch.h','solver/udf/source/model.c',
              'solver/udf/source/film_reservoir.h','solver/inputs/runtime_model.template.set','b24.py'}
    if not required.issubset(cert['sha256']):raise ValueError('Incomplete manifest')
    for key,val in cert['sha256'].items():
        p=(job/key).resolve()
        if not p.is_relative_to(job.resolve()) or digest(p)!=val:raise ValueError('Input changed: '+key)
    return digest(job/'preheat_verified.json')
@contextlib.contextmanager
def exclusive(path):
    file=path.open('a+b')
    try:
        file.seek(0)
        if os.name=='nt':
            import msvcrt
            msvcrt.locking(file.fileno(),msvcrt.LK_NBLCK,1)
        else:
            import fcntl
            fcntl.flock(file,fcntl.LOCK_EX|fcntl.LOCK_NB)
        yield
    finally:file.close()
def dispatch(root,c,ids,launch,resource,stamp):
    slots=validate(c);live={};failed=[];wait=list(ids);last=-1e9;peak=0;launched=0
    def note(event,**kw):
        data=dict(event=event,utc=time.time(),running=list(live),ranks=len(live)*c['ranks_per_case'],**kw)
        print(json.dumps(data),flush=True)
        with (root/'queue.jsonl').open('a',encoding='utf8') as f:f.write(json.dumps(data)+'\n')
    while wait or live:
        for name,proc in list(live.items()):
            rc=proc.poll()
            if rc is None:continue
            del live[name]
            if rc not in (0,75):
                try:
                    with (root/'cases'/name/'out/console.log').open('rb') as file:
                        file.seek(max(0,file.seek(0,2)-5200))
                        print(name,'failure details:',file.read().decode('utf8','replace')[-2600:].encode('ascii','replace').decode(),flush=True)
                except OSError:pass
                failed.append(name)
                if rc!=76:(root/'PAUSE').touch()
                else:note('isolated_numerical_failure',case=name)
            if rc==75:(root/'PAUSE').touch()
            note('exit',case=name,code=rc)
        if (root/'PAUSE').exists():
            wait.clear()
        elif wait and len(live)<slots and time.monotonic()-last>=c['stagger_s']:
            ok,msg=resource()
            if not ok and not live:
                note('insufficient_resources',reason=msg);return 2,peak
            if ok:
                name=wait.pop(0)
                try:live[name]=launch(name,stamp[name])
                except Exception as err:
                    failed.append(name);(root/'PAUSE').touch();note('launch_error',case=name,reason=str(err));continue
                last=time.monotonic();launched+=1
                peak=max(peak,len(live)*c['ranks_per_case'])
                note('launch',case=name,pid=live[name].pid)
        if live or wait:time.sleep(.2)
    note('queue_closed',failed=failed,peak_ranks=peak,launched=launched)
    return (1 if failed else 75 if (root/'PAUSE').exists() else 0),peak
def main():
    ap=argparse.ArgumentParser()
    mode=ap.add_mutually_exclusive_group()
    mode.add_argument('--resume',action='store_true');mode.add_argument('--run',action='store_true');mode.add_argument('--plan',action='store_true')
    mode.add_argument('--gui',choices=IDS);mode.add_argument('--pause',action='store_true')
    ap.add_argument('--only',nargs='+',choices=IDS)
    args=ap.parse_args()
    if args.pause:(ROOT/'PAUSE').touch();return 0
    c=read(ROOT/'queue.json');slots=validate(c)
    ids=[args.gui] if args.gui else list(dict.fromkeys(args.only or IDS))
    jobs={i:ROOT/'cases'/i for i in ids}
    print('case | scale | D mm | geometric capacity mm3 | verification file',flush=True)
    for i,j in jobs.items():
        m=read(j/'geometry.json')
        print(i,m['scale'],round(m['mouth_mm'],5),round(m['capacity_mm3'],7),(j/'preheat_verified.json').exists())
    print('Axis8 Fast1 temperature relaxation',c.get('temperature_urf',0.5))
    print('Maximum concurrent sessions =',min(len(ids),slots),', ranks per case =',c['ranks_per_case'],flush=True)
    if not args.run and not args.resume and not args.gui:
        for name,job in jobs.items():
            gate(job)
            status=job/'out/progress.json'
            if status.exists():print(name,read(status))
        return 0
    if (ROOT/'PAUSE').exists() and args.run:raise SystemExit('PAUSE present. Use Resume.cmd to resume.')
    missing=[i for i,j in jobs.items() if not (j/'preheat_verified.json').exists()]
    if missing:raise SystemExit('Geometry review only. Missing qualified preheats: '+','.join(missing))
    with exclusive(ROOT/'queue.lock'):
        stamp={i:gate(j) for i,j in jobs.items()}
        import psutil
        import signal
        for j in (ROOT/'cases').glob('A*/out/gui.json'):
            p=read(j)
            try: alive=psutil.Process(p['pid']).create_time()==p['created']
            except psutil.NoSuchProcess:alive=False
            if alive:raise SystemExit('Close the GUI opened from this batch before running: '+j.parents[1].name)
        if args.resume:(ROOT/'PAUSE').unlink(missing_ok=True)
        frozen=digest(ROOT/'queue.json')
        def pause(*_):(ROOT/'PAUSE').touch()
        signal.signal(signal.SIGINT,pause)
        def resource():
            if shutil.disk_usage(ROOT).free<c['disk_reserve_GiB']*2**30:return False,'disk'
            if psutil.virtual_memory().available<c['memory_reserve_GiB']*2**30:return False,'RAM'
            return True,''
        def launch(i,fingerprint):
            job=jobs[i];out=job/'out';out.mkdir(exist_ok=True)
            env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONUNBUFFERED='1')
            cmd=[sys.executable,'-B','-X','utf8',str(ROOT/'worker_fast.py'),i,fingerprint,frozen]+(['--gui'] if args.gui else [])
            with (out/'console.log').open('ab') as log:
                return subprocess.Popen(cmd,env=env,cwd=job,stdout=log,stderr=subprocess.STDOUT,
                        creationflags=getattr(subprocess,'CREATE_NEW_PROCESS_GROUP',0))
        status,_=dispatch(ROOT,c,ids,launch,resource,stamp)
        return status
if __name__=='__main__':sys.exit(main())
