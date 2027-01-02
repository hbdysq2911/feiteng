"""Portable, transactional controller for the CV4 adaptive grid."""
import os,sys,argparse,ctypes,msvcrt,uuid,datetime
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from engine import *
from checkpoint100 import Checkpoints,due,check_replay,ReplayMismatch,ReplayDrift
from records import dirs,csvfile,h5py,np,walls,topo
from display8 import configure
def paths(d):return d/'current.json',d/'previous.json'
def together(p):
 return {k:sha(f) for k,f in zip(['case','data'],pair(p))}
def verify(d,m):
 b=d/m['base'];require(together(b)==m['hash'],'case/data pair changed')
 cas,dat=pair(b);t,i=clock(dat)
 require(i==m['step'] and abs(t-m['time_s'])<1.e-12,'time mismatch')
 with h5py.File(cas) as f,h5py.File(dat) as h:
  z=topo(f['meshes/1/faces/zoneTopology'])
  ix=np.concatenate([np.arange(z[k].start,z[k].stop) for k in [35,38,39]])
  w=walls(h,ix)
  require(len(w)==30484 and (w[:,11]==73224).all() and (w[:,28]==i).all() and abs(w[:,4]-t).max()<1.e-12,'history mismatch')
 return b
def seed(d,base=None,dt=None):
 base=base or root/'base/seeded'
 t,i=clock(pair(base)[1])
 m=dict(base='checkpoints/input',step=i,time_s=t,dt_s=dt or 9.2609056424845876e-9,hash=together(base))
 for f,g in zip(pair(base),pair(d/m['base'])):shutil.copyfile(f,g)
 verify(d,m);emit(paths(d)[0],m);return m
def message(text,title,style=0):
 return ctypes.windll.user32.MessageBoxW(None,text,title,style|0x10000)
def user_ready(d,age,limit):
 return message('三维自动 AMR2 已启用。请勿手动 Adapt。\nFluent 已打开，可在主窗口检查网格、物理设置、挂接与云图。\n\n植核后时间 %.8f ms，目标 %.4f ms。\n点击“确定”开始受控计算。请勿同时点击 Fluent 的 Calculate。\n点击“取消”退出，不推进。\n\n暂停时双击 Pause.cmd，当前步完成并保存后退出。\n\n%s'%(age,limit,d),'DoubleB6   |   开始计算',1|0x40)==1
def write_event(d,kind,**kw):
 ev=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),event=kind,**kw)
 with (d/'events.jsonl').open('a',encoding='utf8') as f:f.write(json.dumps(ev,ensure_ascii=False)+'\n')
def stopflag(d):return (d/'PAUSE').is_file()

def _relax(s,omega):
 ev=s.scheme_eval.scheme_eval
 before=float(ev("(rpgetvar 'temperature/relax)"))
 if omega is not None:
  require(math.isfinite(omega) and 0.<omega<=1.,'temperature_relax must be in (0,1]')
  if before!=omega:ev("(rpsetvar 'temperature/relax "+str(omega)+")")
  require(abs(float(ev("(rpgetvar 'temperature/relax)"))-omega)<1.e-9,'energy relaxation not applied')
 return before

def _adaptive(ctl):
 choose(ctl.type,'userdefinedfunction')
 ctl.udf_hook.set_state('dp_adaptive_dt::'+lib)
 require('dp_adaptive_dt' in str(ctl.udf_hook.get_state()),'dt hook')

def _replay(s,ss,cp,rec,ctl,t,i,retry_h):
 # Rebuild only the unpublished-to-Fluent tail. Do not duplicate files, counters or film integrals.
 tail=cp.replay
 if not tail:return t,i
 begin=time.perf_counter()
 write_event(cp.d,'replay_begin',anchor=i,through=cp.step,count=len(tail),session=ss.name)
 try:
  choose(ctl.type,'fixed')
  for j,ref in enumerate(tail):
   ctl.time_step_size.set_state(ref['dt_s'])
   if j and ref.get('retries',0):demand(s,'tana_dp3_retime')
   row=take(s,ss,t,i)
   row.update(session=ss.name,retries=ref.get('retries',0))
   row=rec.collect(s,row,extra=False,write=False)
   check_replay(ref,row)
   t,i=row['time_s'],row['step']
  if retry_h is not None:
   ctl.time_step_size.set_state(retry_h)
   demand(s,'tana_dp3_retime')
  _adaptive(ctl)
 except Exception as e:
  write_event(cp.d,'replay_failed',step=i+1,reason=str(e),session=ss.name)
  if isinstance(e,ReplayDrift):raise
  raise ReplayMismatch(f'Replay stopped after step {i}. Original accepted records retained. {e}') from e
 write_event(cp.d,'replay_ok',step=i,elapsed_s=time.perf_counter()-begin,session=ss.name)
 return t,i

def _append_csv(d,rows,rebuild):
 import csv
 try:
  if rebuild or not (d/'monitor.csv').exists():csvfile(d,rows)
  else:
   with (d/'monitor.csv').open('a',encoding='utf8',newline='') as f:
    csv.DictWriter(f,fieldnames=list(rows[0])).writerow(rows[-1])
  return False
 except PermissionError:
  print('monitor.csv locked. Each accepted step remains in stats.',flush=True)
  return True

def run(d,config,nodes,gui,*,fresh=True,base=None,dt=None,local_steps=None,recovery_test=False,approved=False,retry_at=None):
 from online import OnlineRecords
 import amr
 par=amr.config(config)
 d=Path(d).resolve()
 dirs(d)
 if fresh:
  require(not paths(d)[0].exists(),'existing run, use resume or a new directory')
  seed(d,base,dt)
 cp=Checkpoints(d,verify)
 rows=cp.rows
 until=float(config['target_age_ms']);maxit=int(config['max_iterations'])
 omega=config.get('temperature_relax')
 if omega is not None:omega=float(omega)
 require(math.isfinite(until) and until>0 and maxit>=1,'target and iterations')
 require(local_steps is None or local_steps>=1,'local_steps must be positive')
 limit=local_steps+cp.step if local_steps else None
 if cp.head['time_s']>=.1+until*.001:raise RuntimeError('Target already reached. Increase target_age_ms in settings.json before resuming.')
 if stopflag(d):os.replace(d/'PAUSE',d/('paused_'+uuid.uuid4().hex+'.txt'))
 info=dict(settings=config,threads=nodes,gui=gui,fluent=which(),source=provenance(),scripts={f.name:sha(f) for f in root.glob('*.py')})
 if not (d/'run_config.json').exists():emit(d/'run_config.json',info)
 write_event(d,'open',step=cp.step,anchor=cp.anchor['step'],nodes=nodes,target_ms=until,version='CV4-AMR2')
 asked=approved;attempt=0;h=cp.head['dt_s'];start_step=cp.step
 dirty=True
 while True:
  m=cp.anchor;q=verify(d,m);ss=d/'sessions'/('s'+str(m['step'])+'_'+uuid.uuid4().hex[:8])
  s=None;rec=None
  try:
   tail=cp.replay
   initial_dt=tail[0]['dt_s'] if tail else h
   s,t,i=session(ss,q,initial_dt,nodes,gui)
   require(i==m['step'] and abs(t-m['time_s'])<1e-12,'resume')
   before=_relax(s,omega)
   configure(s,ss,False)
   if gui and not asked:
    if not user_ready(d,(cp.head['time_s']-.1)*1000,until):return 'cancelled'
    asked=True
   ctl=s.settings.solution.run_calculation.transient_controls
   ctl.max_iter_per_time_step.set_state(maxit)
   ctl.time_step_count.set_state(1)
   require(stamp(s)==(t,i),'manual advance')
   require(s.settings.solution.methods.spatial_discretization.discretization_scheme['mp'].get_state()=='geo-reconstruct','VOF scheme changed')
   require('dp_adaptive_dt' in str(ctl.udf_hook.get_state()),'dt hook')
   active=_relax(s,None)
   emit(ss/'effective.json',dict(nodes=nodes,dt=initial_dt,step=i,time=t,methods=s.settings.solution.methods.get_state(),controls=ctl.get_state(),relax_before=before,temperature_relax=active))
   emit(ss/'run_config.json',info)
   write_event(d,'ready',step=i,dt=initial_dt,session=ss.name,temperature_relax=active)
   rec=OnlineRecords(d,pair(q)[0],ss,nodes)
   rec.arm(s,t,i)
   t,i=_replay(s,ss,cp,rec,ctl,t,i,h if attempt else None)
   require(i==cp.step and abs(t-cp.head['time_s'])<1.e-12,'replay head')
   demand(s,'tana_dp3_fast_profile_reset')
   window=time.perf_counter();first=i
   def profile():
    write_event(d,'window',begin=first,end=i,elapsed_s=time.perf_counter()-window,session=ss.name)
    demand(s,'tana_dp3_fast_profile')
   while True:
    low=shutil.disk_usage(d).free<max(2.,float(config['reserve_gb']))*1.e9
    if stopflag(d) or low:
     if i>cp.anchor['step']:
      pending=ss/'pending';save(s,pending);cp.save_now(pending)
     if i>first:profile()
     write_event(d,'low_disk' if low else 'pause_saved',step=i)
     return 'low_disk' if low else 'paused'
    if retry_at and retry_at[0]==i and not attempt:
     _,cap,attempt=retry_at
     h=min(h,cap)
     choose(ctl.type,'fixed')
     ctl.time_step_size.set_state(h)
     demand(s,'tana_dp3_retime')
     _adaptive(ctl)
     write_event(d,'reapply_rejected_step_limit',step=i,retry_dt=h,attempt=attempt)
    wall_start=time.perf_counter()
    if not attempt and (i-100)%par['check_steps']==0:
     rec=amr.boundary(s,rec,cp,t,i,par,write_event)
    started=time.perf_counter()
    row=take(s,ss,t,i);step=row['step']
    if recovery_test and attempt==0 and i==start_step:raise Reject('commissioning only: discard this otherwise converged trial')
    row.update(retries=attempt,session=ss.name,amr_s=started-wall_start)
    final=row['time_s']>=.1+until*.001 or (limit is not None and step>=limit)
    row['controller_s']=time.perf_counter()-started-row['solve_s']
    row=rec.collect(s,row,extra=bool(not rows or final or stopflag(d)),write=True)
    if config.get('audit_online',False) and i==start_step:
     audit=ss/'audit';audit.mkdir()
     save(s,audit/'snapshot')
     emit(audit/'online.json',row)
    row['macro_cum_kg']=(rows[-1]['macro_cum_kg'] if rows else 0.)+(row['evap']-row['cond'])*row['dt_s']
    row['film_source_cum_kg']=(rows[-1]['film_source_cum_kg'] if rows else 0.)+row['film']*row['dt_s']
    extra=bool(final or stopflag(d));p=None;tic=time.perf_counter()
    if due(step,extra):p=ss/'pending';save(s,p)
    row['snapshot_s']=time.perf_counter()-tic if p else 0.
    cp.commit(p,row,wall_start,extra=extra)
    i=step;t=row['time_s'];h=row['dt_s'];attempt=0
    emit(d/'latest_stats.json',row)
    dirty=_append_csv(d,rows,dirty)
    print('ACCEPTED',i,'age(ms)',round((t-.1)*1000,9),'dt(ns)',round(h*1.e9,5),'Pmin',round(row['pabs_min_Pa']),'it',row['iterations'],'s',round(row['cycle_s'],2),flush=True)
    if final or (step-100)%100==0:
     profile()
     window=time.perf_counter();first=i
    if final:return 'target'
  except ReplayDrift as ex:
   ex.retry_at=(cp.step,h,attempt) if attempt else retry_at
   raise
  except Reject as ex:
   attempt+=1
   trial=getattr(ex,'trial_dt',None)
   if trial is not None and math.isfinite(trial) and trial>0:h=trial
   h*=.5;write_event(d,'reject',from_step=cp.step,anchor=cp.anchor['step'],reason=str(ex),attempt=attempt,retry_dt=h)
   print('REJECT',str(ex),'RESTORE',cp.anchor['step'],'REPLAY TO',cp.step,'dt',h,flush=True)
   if attempt>int(config['max_retries']) or h<1.e-10:raise
  finally:
   try:
    if rec is not None:rec.close()
   finally:
    if s:
     try:s.settings.file.stop_transcript()
     except Exception:pass
     s.exit(timeout=20,timeout_force=True,wait=12)
   if rows and dirty:_append_csv(d,rows,True)
def managed(d,cfg,nodes,gui,*,fresh,local_steps=None):
 # Never splice a new trajectory into the old accepted tail. A numerically
 # different replay causes a separate branch with its own ledger and files.
 from restore import branch
 d=Path(d).resolve()
 target=read(d/'current.json').get('progress100',{}).get('head',{}).get('step') if local_steps and not fresh else None
 if target is not None:target+=local_steps
 approved=False;retry_at=None
 for count in range(int(cfg['max_retries'])+1):
  try:
   status=run(d,cfg,nodes,gui,fresh=fresh,local_steps=local_steps,approved=approved,retry_at=retry_at)
   write_event(d,status)
   return d,status
  except ReplayDrift as exc:
   if count>=int(cfg['max_retries']) or not cfg['recompute_on_drift']:raise
   cp=Checkpoints(d,verify)
   if not cp.replay or stopflag(d):raise
   require(read(d.parent.parent/'latest_run.json')['name']==d.name,'latest run changed')
   child=branch(d,cp.anchor)
   retry_at=exc.retry_at
   link=dict(anchor=cp.anchor['step'],previous_head=cp.step,reason=str(exc),retry_at=retry_at)
   write_event(d,'recomputed_in_new_branch',child=child.name,**link)
   write_event(child,'recompute',parent=d.name,**link)
   print('REPLAY DRIFT. Preserved old records at',d,'Recomputing from verified pair',cp.anchor['step'],'in',child,flush=True)
   d=child;approved=True;fresh=False
   if target is not None:local_steps=target-cp.anchor['step']
  except Exception:
   write_event(d,'error',details=traceback.format_exc())
   raise

def main():
 cli=argparse.ArgumentParser();cli.add_argument('mode',choices=('new','resume','pause','check','verify','csv'));cli.add_argument('--local',action='store_true')
 a=cli.parse_args();key=root/'latest_run.json';cfg=read(root/'settings.json')
 if a.mode in ('verify','pause','csv','resume'):
  d=(root/'runs'/read(key)['name']).resolve();require(d.parent==(root/'runs').resolve(),'run path')
  if a.mode=='pause':(d/'PAUSE').write_text('pause after accepted step');print('Pause requested',d);return
 if a.mode=='check':import amr;amr.config(cfg);print('Ready',len(provenance()),which());return
 with (root/'run.lock').open('a+b') as fp:
  fp.seek(0);msvcrt.locking(fp.fileno(),msvcrt.LK_NBLCK,1)
  if a.mode in ('csv','verify'):
   cp=Checkpoints(d,verify)
   if a.mode=='csv':csvfile(d,cp.rows)
   else:print('Verified',cp.anchor['base'],'step',cp.anchor['step'],'head',cp.step,'replay',len(cp.replay))
   return
  provenance()
  if a.mode=='new':
   d=root/'runs'/(time.strftime('%Y%m%d_%H%M%S')+'_'+uuid.uuid4().hex[:5]);d.mkdir(parents=True)
   if key.exists():shutil.copyfile(key,d/'previous_run.json')
   emit(key,dict(name=d.name))
  d,status=managed(d,cfg,2 if a.local else int(cfg['server_processes']),True,fresh=a.mode=='new')
  print('STATUS',status,d)
if __name__=='__main__':main()
