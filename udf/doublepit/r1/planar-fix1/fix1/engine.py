"""R1 planar 2ddp. Controller owns the accepted clock. No physical field is modified here."""
import sys,os,shutil,time,json,re,hashlib,traceback,math
from pathlib import Path
patch=Path(__file__).resolve().parent
root=patch.parent
sys.path.insert(1,str(root))
import psutil
from portable_case import prepare_at_run,clock
spec=json.loads((root/'planar.json').read_bytes())
lib=spec['lib'];pitch=spec['pitch'];signature=spec['signature'];nc=spec['cells'];nw=spec['faces']
assert (pitch,nc,nw,lib,signature) in ((2,66761,646,'dp2r2',72221),(3,68162,647,'dp2r3',72321))
def sha(f):
 h=hashlib.sha256()
 with Path(f).open('rb') as fp:
  for x in iter(lambda:fp.read(1048576),b''):h.update(x)
 return h.hexdigest()
def emit(p,d):
 t=p.with_suffix(p.suffix+'.tmp')
 t.write_text(json.dumps(d,indent=2,allow_nan=False,ensure_ascii=False),encoding='utf8');os.replace(t,p)
def read(p):return json.loads(p.read_bytes())
def require(flag,msg):
 if not flag:raise RuntimeError(msg)
def which():
 loc=[os.environ.get('FLUENT_EXE',''),os.path.join(os.environ.get('AWP_ROOT251',''),'fluent','ntbin','win64','fluent.exe')]
 loc.extend(x+':/Program Files/ANSYS Inc/v251/fluent/ntbin/win64/fluent.exe' for x in 'CDE')
 for q in loc:
  if Path(q).is_file():return str(Path(q).resolve())
 raise RuntimeError('Set FLUENT_EXE to the 2025 R1 executable.')
def choose(v,t):
 for x in v.allowed_values():
  if re.sub('[^a-z]','',x.lower())==t:
   v.set_state(x);require(v.get_state()==x,t);return
 raise ValueError(t)
def pair(path):return [path.parent/(path.name+'.'+ext+'.h5') for ext in ('cas','dat')]
def stamp(s):return (float(s.scheme_eval.scheme_eval("(rpgetvar 'flow-time)")),int(s.scheme_eval.scheme_eval("(rpgetvar 'time-step)")))
def demand(s,fn):s.tui.define.user_defined.execute_on_demand(json.dumps(fn+'::'+lib))
class Reject(Exception):pass
def provenance():
 m=read(root/'fingerprints.json')
 sig=read(patch/'verified.json')
 require(sig['base'][str(pitch)]==m,'Expected original DoubleB6_2D Long1')
 for name,val in sig['fix'].items():require(sha(patch/name)==val,'Fix1 fingerprint: '+name)
 for name,val in m.items():require(sha(root/name)==val,'Fingerprint: '+name)
 return dict(base=m,fix=sig['fix'])
def session(d,base,dt,nodes,gui):
 import ansys.fluent.core as pf
 pf.utils.search=lambda *a,**k:[]
 require(1.e-10<=dt<=3.e-7,'unsafe dt')
 d.mkdir(parents=True)
 for x in ('tmp','legacy_redirect','reports','fields'):(d/x).mkdir()
 shutil.copytree(patch/lib,d/lib)
 os.environ.update(TEMP=str(d/'tmp'),TMP=str(d/'tmp'))
 case,data=prepare_at_run(*pair(base),d/'input',d/lib/'src')
 t,i=clock(data)
 require(t>=.1-1e-12 and i>=100,'unheated')
 print('open',base,t,i,dt,nodes,flush=True)
 s=pf.launch_fluent(fluent_path=which(),product_version='25.1',dimension=2,precision='double',processor_count=nodes,mode='solver',ui_mode='gui' if gui else 'no_gui',cwd=str(d),start_timeout=210,start_transcript=False,start_watchdog=False,cleanup_on_exit=True)
 try:
  a=s.settings;a.file.start_transcript(file_name=(d/'native.trn').as_posix())
  s.tui.define.user_defined.auto_compile_compiled_udfs('no')
  a.file.convert_hanging_nodes_during_read.set_state(False)
  a.file.read_case(file_name=case.as_posix());a.file.read_data(file_name=data.as_posix())
  now,k=stamp(s);require(i==k and abs(now-t)<1e-12,'read clock')
  for hook,fn in [('adjust','update'),('execute-at-end','commit')]:
   require(list(s.scheme_eval.scheme_eval(f"(rpgetvar 'udf/{hook}-fcns)"))==[f'tana_dp2_{fn}::{lib}'],'hook '+hook)
  ctl=a.solution.run_calculation.transient_controls
  choose(ctl.type,'fixed');ctl.time_step_size.set_state(dt)
  a.solution.methods.multiphase_numerics.advanced_stability_controls.equation_order.solve_exp_vof_at_end.set_state(True)
  require(a.solution.methods.multiphase_numerics.advanced_stability_controls.equation_order.solve_exp_vof_at_end.get_state(),'VOF order')
  demand(s,'tana_dp2_resume');demand(s,'tana_dp2_step_trace_on')
  choose(ctl.type,'userdefinedfunction');ctl.udf_hook.set_state('dp_adaptive_dt::'+lib)
  ctl.time_step_count.set_state(1);ctl.max_iter_per_time_step.set_state(90)
  mp=a.solution.methods.spatial_discretization.discretization_scheme['mp']
  mp.set_state('geo-reconstruct');require(mp.get_state()=='geo-reconstruct','VOF scheme')
  tr=(d/'native.trn').read_text(errors='ignore')
  ranks=re.findall(r'(?m)^n[0-9]+\*?\s+',tr)
  require(len(ranks)==nodes,'rank count '+str(len(ranks)))
  require(f'R1_P2_{pitch}mm; RESUMED accepted' in tr,'resume')
  print('READY',t,i,nodes,flush=True)
  return s,t,i
 except BaseException:
  s.exit(timeout=20,timeout_force=True,wait=12);raise
class StepFailure(Reject):
 def __init__(self,q):
  import long1_trace as tr
  self.details=q
  super().__init__(tr.describe(q))
def take(s,d,t,i,cap=90):
 import long1_trace as tr
 path=d/'native.trn';off=path.stat().st_size
 start=time.perf_counter();exc=None
 try:s.settings.solution.run_calculation.calculate()
 except Exception as er:exc=str(er)[:800]
 elapsed=time.perf_counter()-start
 q,vals,txt=tr.read_chunk(path,off,i+1,cap)
 q.update(start_s=t,offset=off,solve_s=elapsed)
 if exc is not None:
  q['exception']=exc
  if q['reason']=='ok':q['reason']='solver_exception'
 def reject(cause):
  q['reason']=cause;emit(d/'failed.json',q)
  raise StepFailure(q)
 if q['reason']!='ok':reject(q['reason'])
 u,k=stamp(s)
 if not (u>t and k==i+1):reject('clock_mismatch')
 raw,c,dp=vals
 if not (abs(raw['time_s']-u)<1.e-12 and abs(u-t-raw['dt_s'])<1e-13 and
         1.e-10<=raw['dt_s']<=3.e-7*(1.+1.e-12)):reject('source_clock')
 if raw['evap']!=raw['raw_evap'] or raw['cond']!=raw['raw_cond']:reject('source_modified')
 if not c['pabs_min_Pa']>0:reject('nonpositive_pressure')
 if not 0<=c['joint_raw_Co']<=.9:reject('excess_co')
 return dict(step=k,time_s=u,age_ms=(u-.1)*1000,solve_s=elapsed,iterations=q['iterations'],continuity=q['residuals']['continuity'],**{x:y for x,y in raw.items() if x!='time_s'},**c,**dp)

def save(s,p):
 demand(s,'dp_sync')
 require(not any(x.exists() for x in pair(p)),'temporary snapshot conflict')
 s.settings.file.write_case_data(file_name=pair(p)[0].as_posix())
 require(all(x.stat().st_size>1000000 for x in pair(p)),'pair missing')
