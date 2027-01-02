"""Portable, transactional controller for the fixed Iter12S planar grid."""
import os,sys,argparse,ctypes,msvcrt,uuid,datetime
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from engine import *
from checkpoint100 import Checkpoints,due,check_replay,ReplayMismatch
from records import Records,dirs,csvfile,h5py,np,walls,topo
from display8 import configure
def paths(d):return d/'current.json',d/'previous.json'
def together(p):
 return {k:sha(f) for k,f in zip(['case','data'],pair(p))}
def verify(d,m):
 b=d/m['base'];require(together(b)==m['hash'],'case/data pair changed')
 cas,dat=pair(b);t,i=clock(dat)
 require(i==m['step'] and abs(t-m['time_s'])<1.e-12,'time mismatch')
 with h5py.File(cas) as f,h5py.File(dat) as h:
  cells=topo(f['meshes/1/cells/zoneTopology'])
  require(max(z.stop for z in cells.values())==nc and set(cells)=={125,179,152,206},'wrong planar grid')
  z=topo(f['meshes/1/faces/zoneTopology'])
  ix=np.concatenate([np.arange(z[k].start,z[k].stop) for k in [35,38,39]])
  w=walls(h,ix)
  require(len(w)==nw and (w[:,11]==signature).all() and (w[:,28]==i).all() and abs(w[:,4]-t).max()<1.e-12,'history mismatch')
 return b
def seed(d,base=None,dt=None):
 base=base or root/'base/seeded'
 t,i=clock(pair(base)[1])
 m=dict(base='checkpoints/input',step=i,time_s=t,dt_s=dt or 1.5625e-8,hash=together(base))
 for f,g in zip(pair(base),pair(d/m['base'])):shutil.copyfile(f,g)
 verify(d,m);emit(paths(d)[0],m);return m
def message(text,title,style=0):
 return ctypes.windll.user32.MessageBoxW(None,text,title,style|0x10000)
def user_ready(d,age,limit):
 return message('Iter12S 数值试验版。未验证整周期。首步收紧流动残差，之后 [0.43, 0.75, 0.82]。请先检查设置及云图。\n\n植核后时间 %.8f ms，目标 %.4f ms。\n点击“确定”开始受控计算。请勿同时点击 Fluent 的 Calculate。\n点击“取消”退出，不推进。\n\n暂停时双击 Pause.cmd，当前步完成并保存后退出。\n\n%s'%(age,limit,d),f'DoubleB6 Iter12S   |   平面 {pitch} mm   |   开始计算',1|0x40)==1
def write_event(d,kind,**kw):
 ev=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),event=kind,**kw)
 with (d/'events.jsonl').open('a',encoding='utf8') as f:f.write(json.dumps(ev,ensure_ascii=False)+'\n')
def stopflag(d):return (d/'PAUSE').is_file()
def previous_failure(d,m):
 # Only a matching last failed attempt can change the first resume proposal.
 import long1_trace as tr
 path=d/'events.jsonl'
 if not path.is_file():return None
 last=None;failed=False
 for ln in path.read_text(encoding='utf8').splitlines():
  if not ln.strip():continue
  e=json.loads(ln)
  if e.get('event')=='ready':last=e;failed=False
  if e.get('event')=='reject':failed=(e.get('from_step')==m['step'])
 if not (last and failed and last.get('step',m['step']+1)<=m['step']):return None
 name=last['session']
 if not re.fullmatch(r's\d+_[0-9a-f]{8}',name):return None
 p=d/'sessions'/name/'native.trn'
 if not p.is_file():return None
 q=tr.tail(p)
 if q and q['step']==m['step']+1:return q
 return None
def pressure_request(m):
 return min(3.e-7,2.*m['dt_s'])
def retry_policy(q,h,m,tried):
 cause=q['reason']
 used=q.get('dt_printed') or h
 if not (math.isfinite(used) and used>0.):return None
 if cause=='nonpositive_pressure':
  new=pressure_request(m)
  if not tried and new>used*(1.+1.e-7):return new
 elif cause in ('iteration_limit','excess_co'):
  new=used*.5
  if new>=1.e-10:return new
 return None

def _adaptive(ctl):
 choose(ctl.type,'userdefinedfunction')
 ctl.udf_hook.set_state('dp_adaptive_dt::'+lib)
 require('dp_adaptive_dt' in str(ctl.udf_hook.get_state()),'dt hook')

def _replay(s,ss,cp,rec,ctl,t,i,retry_h):
 import iteration_control
 # Rebuild only the unpublished-to-Fluent tail. Do not duplicate files, counters or film integrals.
 tail=cp.replay
 if not tail:return t,i
 begin=time.perf_counter()
 write_event(cp.d,'replay_begin',anchor=i,through=cp.step,count=len(tail),session=ss.name)
 try:
  choose(ctl.type,'fixed')
  for j,ref in enumerate(tail):
   ctl.time_step_size.set_state(ref['dt_s'])
   if j and ref.get('retries',0):demand(s,'tana_dp2_retime')
   if i==101:iteration_control.apply(s,ss,i)
   row=take(s,ss,t,i,int(ctl.max_iter_per_time_step.get_state()))
   row.update(session=ss.name,retries=ref.get('retries',0))
   row=rec.collect(s,row,extra=False,write=False)
   check_replay(ref,row)
   t,i=row['time_s'],row['step']
  if retry_h is not None:
   ctl.time_step_size.set_state(retry_h)
   demand(s,'tana_dp2_retime')
  _adaptive(ctl)
 except Exception as e:
  write_event(cp.d,'replay_failed',step=i+1,reason=str(e),session=ss.name)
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

def run(d,config,nodes,gui,*,fresh=True,base=None,dt=None,local_steps=None):
 from online import OnlineRecords
 d=Path(d).resolve()
 dirs(d)
 if fresh:
  require(not paths(d)[0].exists(),'existing run, use resume or a new directory')
  seed(d,base,dt)
 cp=Checkpoints(d,verify)
 rows=cp.rows
 until=float(config['target_age_ms']);maxit=int(config['max_iterations'])
 require(math.isfinite(until) and until>0 and maxit>=1,'target and iterations')
 require(local_steps is None or local_steps>=1,'local_steps must be positive')
 limit=local_steps+cp.step if local_steps else None
 if cp.head['time_s']>=.1+until*.001:raise RuntimeError('Target already reached. Increase target_age_ms in settings.json before resuming.')
 if stopflag(d):os.replace(d/'PAUSE',d/('paused_'+uuid.uuid4().hex+'.txt'))
 info=dict(settings=config,threads=nodes,gui=gui,fluent=which(),source=provenance(),scripts={f.name:sha(f) for f in root.glob('*.py')})
 if not (d/'run_config.json').exists():emit(d/'run_config.json',info)
 write_event(d,'open',step=cp.step,anchor=cp.anchor['step'],nodes=nodes,target_ms=until,version=f'R1-P2-{pitch}mm-Iter12S')
 asked=False;attempt=0;h=min(cp.head['dt_s'],1.5e-7);start_step=cp.step
 pressure_tried=False
 prior=previous_failure(d,cp.head) if not fresh else None
 if prior and prior['reason']=='nonpositive_pressure':
  h=pressure_request(cp.head);pressure_tried=True
  write_event(d,'resume_pressure_retry',step=cp.step,proposal_s=h,old=prior)
 dirty=True
 while True:
  m=cp.anchor;q=verify(d,m);ss=d/'sessions'/('s'+str(m['step'])+'_'+uuid.uuid4().hex[:8])
  s=None;rec=None
  try:
   tail=cp.replay
   initial_dt=tail[0]['dt_s'] if tail else h
   s,t,i=session(ss,q,initial_dt,nodes,gui)
   import iteration_control
   iteration_control.apply(s,ss,i)
   require(i==m['step'] and abs(t-m['time_s'])<1e-12,'resume')
   configure(s,ss,False)
   if gui and not asked:
    if not user_ready(d,(cp.head['time_s']-.1)*1000,until):return 'cancelled'
    asked=True
   iteration_control.check(s,i)
   ctl=s.settings.solution.run_calculation.transient_controls
   ctl.max_iter_per_time_step.set_state(maxit)
   ctl.time_step_count.set_state(1)
   require(stamp(s)==(t,i),'manual advance')
   require(s.settings.solution.methods.spatial_discretization.discretization_scheme['mp'].get_state()=='geo-reconstruct','VOF scheme changed')
   require('dp_adaptive_dt' in str(ctl.udf_hook.get_state()),'dt hook')
   emit(ss/'effective.json',dict(nodes=nodes,dt=initial_dt,step=i,time=t,methods=s.settings.solution.methods.get_state(),controls=ctl.get_state()))
   emit(ss/'run_config.json',info)
   write_event(d,'ready',step=i,dt=initial_dt,session=ss.name)
   rec=OnlineRecords(d,pair(q)[0],ss,nodes)
   demand(s,'dp_arm_capture')
   t,i=_replay(s,ss,cp,rec,ctl,t,i,h if attempt or pressure_tried else None)
   require(i==cp.step and abs(t-cp.head['time_s'])<1.e-12,'replay head')
   demand(s,'tana_dp2_fast_profile_reset')
   window=time.perf_counter();first=i
   def profile():
    write_event(d,'window',begin=first,end=i,elapsed_s=time.perf_counter()-window,session=ss.name)
    demand(s,'tana_dp2_fast_profile')
   while True:
    low=shutil.disk_usage(d).free<max(2.,float(config['reserve_gb']))*1.e9
    if stopflag(d) or low:
     if i>cp.anchor['step']:
      pending=ss/'pending';save(s,pending);cp.save_now(pending)
     if i>first:profile()
     write_event(d,'low_disk' if low else 'pause_saved',step=i)
     return 'low_disk' if low else 'paused'
    started=time.perf_counter()
    if i==101:iteration_control.apply(s,ss,i)
    row=take(s,ss,t,i,maxit);step=row['step']
    row.update(retries=attempt,session=ss.name)
    final=row['time_s']>=.1+until*.001 or (limit is not None and step>=limit)
    row['controller_s']=time.perf_counter()-started-row['solve_s']
    row=rec.collect(s,row,extra=bool(not rows or final or stopflag(d)),write=True)
    row['macro_cum_kg_m']=(rows[-1]['macro_cum_kg_m'] if rows else 0.)+(row['evap']-row['cond'])*row['dt_s']
    row['film_source_cum_kg_m']=(rows[-1]['film_source_cum_kg_m'] if rows else 0.)+row['film']*row['dt_s']
    extra=bool(final or stopflag(d));p=None;tic=time.perf_counter()
    if due(step,extra):p=ss/'pending';save(s,p)
    row['snapshot_s']=time.perf_counter()-tic if p else 0.
    cp.commit(p,row,started,extra=extra)
    i=step;t=row['time_s'];h=row['dt_s'];attempt=0;pressure_tried=False
    emit(d/'latest_stats.json',row)
    dirty=_append_csv(d,rows,dirty)
    print('ACCEPTED',i,'age(ms)',round((t-.1)*1000,9),'dt(ns)',round(h*1.e9,5),'Pmin',round(row['pabs_min_Pa']),'it',row['iterations'],'s',round(row['cycle_s'],2),flush=True)
    if row['outside_core_m2']>0 and (len(rows)==1 or rows[-2]['outside_core_m2']==0 or i%100==0):
     print('PATH1: vapor beyond inner fine band, check lateral grid sensitivity | area m2',row['outside_core_m2'],flush=True)
    if final or (step-100)%100==0:
     profile()
     window=time.perf_counter();first=i
    if final:return 'target'
  except StepFailure as ex:
   attempt+=1
   proposed=retry_policy(ex.details,h,cp.head,pressure_tried)
   if attempt>int(config['max_retries']) or stopflag(d):proposed=None
   write_event(d,'reject',from_step=cp.step,reason=ex.details['reason'],detail=ex.details,attempt=attempt,retry_dt=proposed,session=ss.name)
   print('REJECT',str(ex),'see',ss/'failed.json',flush=True)
   if proposed is None:raise
   if ex.details['reason']=='nonpositive_pressure':pressure_tried=True
   h=proposed
   print('RESTORE',cp.step,'requested dt(ns)',h*1.e9,flush=True)
  finally:
   try:
    if rec is not None:rec.close()
   finally:
    if s:
     try:s.settings.file.stop_transcript()
     except Exception:pass
     s.exit(timeout=20,timeout_force=True,wait=12)
   if rows and dirty:_append_csv(d,rows,True)
def main():
 cli=argparse.ArgumentParser();cli.add_argument('mode',choices=('new','resume','pause','check','verify','csv'));cli.add_argument('--local',action='store_true')
 a=cli.parse_args();key=root/'latest_run.json';cfg=read(root/'settings.json')
 if a.mode in ('verify','pause','csv','resume'):
  d=(root/'runs'/read(key)['name']).resolve();require(d.parent==(root/'runs').resolve(),'run path')
  if a.mode=='pause':(d/'PAUSE').write_text('pause after accepted step');print('Pause requested',d);return
 if a.mode=='check':print('Ready',len(provenance()),which());return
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
  try:
   status=run(d,cfg,4 if a.local else int(cfg['server_processes']),True,fresh=a.mode=='new')
   write_event(d,status);print('STATUS',status,d)
  except Exception:
   write_event(d,'error',details=traceback.format_exc());raise
if __name__=='__main__':main()
