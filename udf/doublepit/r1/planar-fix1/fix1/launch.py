"""Portable, transactional controller for the fixed CV4 static far-field grid."""
import os,sys,argparse,ctypes,msvcrt,uuid,datetime
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from engine import *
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
def commit(d,m,temp,row,elapsed,extra=False):
 # Alternate bounded slots. current.json always points to a complete pair.
 step=row['step'];require(step==m['step']+1,'continuation step')
 permanent=(step-100)%1000==0 or extra
 name=f'checkpoints/step{step:08d}' if permanent else f'rolling/slot{step%2}'
 q=d/name;require(os.path.normcase(str(q))!=os.path.normcase(str(d/m['base'])),'slot')
 h=together(temp)
 for f,p in zip(pair(temp),pair(q)):os.replace(f,p)
 if permanent:require(together(q)==h,'checkpoint checksum')
 new=dict(base=name,step=step,time_s=row['time_s'],dt_s=row['dt_s'],hash=h)
 row.update(archive=permanent,cycle_s=time.perf_counter()-elapsed)
 emit(d/'stats'/f'{step:08d}.json',row)
 if permanent:emit(q.with_suffix('.json'),new)
 emit(paths(d)[1],m);emit(paths(d)[0],new)
 return new
def message(text,title,style=0):
 return ctypes.windll.user32.MessageBoxW(None,text,title,style|0x10000)
def user_ready(d,age,limit):
 return message('Fluent 已打开，可在主窗口检查网格、物理设置、挂接与云图。\n\n植核后时间 %.8f ms，目标 %.4f ms。\n点击“确定”开始受控计算。请勿同时点击 Fluent 的 Calculate。\n点击“取消”退出，不推进。\n\n暂停时双击 Pause.cmd，当前步完成并保存后退出。\n\n%s'%(age,limit,d),f'DoubleB6 Fix1   |   平面 {pitch} mm   |   开始计算',1|0x40)==1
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
def freeze_pair(d,m):
 """Retain the two pre-patch accepted inputs independently of the rotating slots."""
 src=verify(d,m);dst=d/'checkpoints'/('step%08d'%m['step'])
 if dst==src:return
 doc=dict(m,base=dst.relative_to(d).as_posix())
 for srcfile,dstfile in zip(pair(src),pair(dst)):
  if not dstfile.exists():
   tmp=dstfile.with_suffix('.'+uuid.uuid4().hex+'.part')
   shutil.copyfile(srcfile,tmp)
   os.rename(tmp,dstfile)
 verify(d,doc)
 if dst.with_suffix('.json').is_file():
  require(read(dst.with_suffix('.json'))==doc,'checkpoint conflict')
 else:emit(dst.with_suffix('.json'),doc)
def protect(d,m):
 saved=d/'long1_input'
 if (saved/'manifest.json').exists():return
 saved.mkdir(exist_ok=True)
 freeze_pair(d,m)
 if paths(d)[1].exists():
  prev=read(paths(d)[1])
  if prev['step']==m['step']-1:freeze_pair(d,prev)
 for f in ('run_config.json','monitor.csv','current.json','previous.json','events.jsonl'):
  if (d/f).is_file() and not (saved/f).exists():shutil.copyfile(d/f,saved/f)
 emit(saved/'manifest.json',dict(step=m['step'],files={f.name:sha(f) for f in saved.iterdir() if f.is_file()}))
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

def run(d,config,nodes,gui,*,fresh=True,base=None,dt=None,local_steps=None):
 dirs(d);m=seed(d,base,dt) if fresh else read(paths(d)[0])
 if not fresh:
  verify(d,m)
  protect(d,m)
 until=float(config['target_age_ms']);maxit=int(config['max_iterations'])
 require(math.isfinite(until) and until>0 and maxit>=1,'target and iterations')
 limit=local_steps+m['step'] if local_steps else None
 if m['time_s']>=.1+until*.001:raise RuntimeError('Target already reached. Increase target_age_ms in settings.json before resuming.')
 if stopflag(d):os.replace(d/'PAUSE',d/('paused_'+uuid.uuid4().hex+'.txt'))
 emit(d/'run_config.json',dict(settings=config,threads=nodes,gui=gui,fluent=which(),source=provenance(),scripts={f.name:sha(f) for f in patch.glob('*.py')}))
 write_event(d,'open',step=m['step'],nodes=nodes,target_ms=until,version=f'R1-P2-{pitch}mm-Long1-Fix1')
 rows=[read(p) for p in sorted((d/'stats').glob('*.json')) if int(p.stem)<=m['step']]
 if rows:require(rows[-1]['step']==m['step'],'stats incomplete')
 asked=False;attempt=0;h=min(m['dt_s'],1.5e-7);start_step=m['step']
 pressure_tried=False
 prior=previous_failure(d,m) if not fresh else None
 if prior and prior['reason']=='nonpositive_pressure':
  h=pressure_request(m);pressure_tried=True
  write_event(d,'resume_pressure_retry',step=m['step'],proposal_s=h,old=prior)
 print('Long1 Fix1 |',pitch,'mm | accepted step',start_step,'| first requested dt(ns)',h*1.e9,'| pressure retry',pressure_tried,flush=True)
 while True:
  q=verify(d,m);ss=d/'sessions'/('s'+str(m['step'])+'_'+uuid.uuid4().hex[:8])
  s=None;rec=None
  try:
   s,t,i=session(ss,q,h,nodes,gui)
   require(i==m['step'] and abs(t-m['time_s'])<1e-12,'resume')
   configure(s,ss,False)
   if gui and not asked:
    if not user_ready(d,(t-.1)*1000,until):return 'cancelled'
    asked=True
   ctl=s.settings.solution.run_calculation.transient_controls
   ctl.max_iter_per_time_step.set_state(maxit)
   ctl.time_step_count.set_state(1)
   require(stamp(s)==(t,i),'manual advance')
   require(s.settings.solution.methods.spatial_discretization.discretization_scheme['mp'].get_state()=='geo-reconstruct','VOF scheme changed')
   require('dp_adaptive_dt' in str(ctl.udf_hook.get_state()),'dt hook')
   # Record effective settings after GUI inspection. Never restore an old UDF history into a changed mesh.
   emit(ss/'effective.json',dict(nodes=nodes,dt=h,step=i,time=t,methods=s.settings.solution.methods.get_state(),controls=ctl.get_state()))
   write_event(d,'ready',step=i,dt=h,session=ss.name)
   while not stopflag(d):
    if shutil.disk_usage(d).free<max(2.,float(config['reserve_gb']))*1.e9:
     write_event(d,'low_disk',step=i);return 'low_disk'
    started=time.perf_counter()
    row=take(s,ss,t,i,maxit);step=row['step']
    row.update(retries=attempt,session=ss.name)
    final=row['time_s']>=.1+until*.001 or (limit is not None and step>=limit)
    p=ss/'pending';save(s,p)
    if rec is None:rec=Records(d,pair(p)[0],ss.name)
    row=rec.collect(p,row,extra=bool(not rows or final or stopflag(d)))
    # Record unmodified independent-film source separately; do not turn budget mismatch into a stop.
    row['macro_cum_kg_m']=(rows[-1]['macro_cum_kg_m'] if rows else 0.)+(row['evap']-row['cond'])*row['dt_s']
    row['film_source_cum_kg_m']=(rows[-1]['film_source_cum_kg_m'] if rows else 0.)+row['film']*row['dt_s']
    m=commit(d,m,p,row,started,bool(final or stopflag(d)))
    i=step;t=m['time_s'];h=m['dt_s'];attempt=0;pressure_tried=False;rows.append(row)
    emit(d/'latest_stats.json',row)
    try:
     if len(rows)==1 or i%100==0:csvfile(d,rows)
     else:
      with (d/'monitor.csv').open('a',encoding='utf8',newline='') as f:
       import csv
       csv.DictWriter(f,fieldnames=list(rows[0])).writerow(row)
    except PermissionError:print('monitor.csv locked. Each step is retained in stats.',flush=True)
    print('ACCEPTED',i,'age(ms)',round((t-.1)*1000,9),'dt(ns)',round(h*1.e9,5),'Pmin',round(row['pabs_min_Pa']),'it',row['iterations'],'s',round(row['cycle_s'],2),flush=True)
    if final:return 'target'
   return 'paused'
  except StepFailure as ex:
   attempt+=1
   proposed=retry_policy(ex.details,h,m,pressure_tried)
   if attempt>int(config['max_retries']) or stopflag(d):proposed=None
   write_event(d,'reject',from_step=m['step'],reason=ex.details['reason'],detail=ex.details,attempt=attempt,retry_dt=proposed,session=ss.name)
   print('REJECT',str(ex),'see',ss/'failed.json',flush=True)
   if proposed is None:raise
   if ex.details['reason']=='nonpositive_pressure':pressure_tried=True
   h=proposed
   print('RESTORE',m['step'],'requested dt(ns)',h*1.e9,flush=True)
  finally:
   if s:
    try:s.settings.file.stop_transcript()
    except Exception:pass
    s.exit(timeout=20,timeout_force=True,wait=12)
   if rows and m['step']>start_step:
    try:csvfile(d,rows)
    except PermissionError:pass
def main():
 cli=argparse.ArgumentParser();cli.add_argument('mode',choices=('new','resume','pause','check','verify','csv'));cli.add_argument('--local',action='store_true')
 a=cli.parse_args();key=root/'latest_run.json';cfg=read(root/'settings.json')
 if a.mode in ('verify','pause','csv','resume'):
  d=(root/'runs'/read(key)['name']).resolve();require(d.parent==(root/'runs').resolve(),'run path')
  if a.mode=='pause':(d/'PAUSE').write_text('pause after accepted step');print('Pause requested',d);return
  if a.mode=='verify':print('Verified',verify(d,read(paths(d)[0])));return
  if a.mode=='csv':csvfile(d,[read(f) for f in sorted((d/'stats').glob('*.json')) if int(f.stem)<=read(paths(d)[0])['step']]);return
 if a.mode=='check':print('Ready',len(provenance()),which());return
 with (root/'run.lock').open('a+b') as fp:
  fp.seek(0);msvcrt.locking(fp.fileno(),msvcrt.LK_NBLCK,1)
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
