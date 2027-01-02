"""Compare numerical solver controls sequentially from one identical seeded pair."""
import sys,os,shutil,time,traceback
from pathlib import Path
src=Path(__file__).resolve().parent
sys.path.insert(0,str(src))
import tune
from model import get,put,rd,v,r,prev,s
pitch=int(sys.argv[1]);nr=2;steps=4
b=s/f'J{pitch}' if sys.argv[2].startswith('j') else prev/f'P{pitch}';sys.path.insert(0,str(b))
import launch as l,online,ansys.fluent.core as pf
real_launch=pf.launch_fluent
def hidden(*a,**kw):
 kw['ui_mode']='hidden_gui'
 return real_launch(*a,**kw)
pf.launch_fluent=hidden
l.user_ready=lambda *p:True
session=l.session
# Ask Fluent for native per-window costs outside the application wall timer.
invoke=l.demand
def traced(solver,hook):
 result=invoke(solver,hook)
 if hook in ('tana_dp2_fast_profile_reset','tana_dp2_fast_profile'):
  try:
   tm=solver.tui.parallel.timer
   if hook.endswith('_reset'):tm.reset()
   else:tm.usage()
  except Exception as exc:print('Optional performance timer unavailable:',str(exc)[:160],flush=True)
 return result
l.demand=traced
record=online.OnlineRecords
sol=None;home=None
class Lease:
 def __getattr__(self,k):return getattr(sol,k)
 def exit(self,**kw):pass
class Records(record):
 def __init__(self,d,case,ss,nodes):
  super().__init__(d,case,ss,nodes)
  # Each new run has its own shared memory key. Fluent keeps the first launch cwd.
  if ss!=home:shutil.copyfile(ss/'capture.id',home/'capture.id')
online.OnlineRecords=Records
def attach(ss,q,h,nodes,gui):
 global sol,home
 assert nodes==nr and gui
 if sol is None:
  sol,t,i=session(ss,q,h,nodes,gui)
  home=ss
 else:
  ss.mkdir(parents=True)
  for name in ('tmp','legacy_redirect','reports','fields'):(ss/name).mkdir()
  shutil.copytree(b/l.lib,ss/l.lib)
  assert l.together(q)==l.together(b/'base/seeded')
  a=sol.settings
  a.file.start_transcript(file_name=(ss/'native.trn').as_posix())
  a.file.convert_hanging_nodes_during_read.set_state(False)
  case,data=l.pair(home/'input')
  a.file.read_case(file_name=case.as_posix());a.file.read_data(file_name=data.as_posix())
  t,i=l.clock(data)
  assert l.stamp(sol)==(t,i)
  for hook,fn in [('adjust','update'),('execute-at-end','commit')]:
   assert list(sol.scheme_eval.scheme_eval(f"(rpgetvar 'udf/{hook}-fcns)"))==[f'tana_dp2_{fn}::{l.lib}']
  ctl=a.solution.run_calculation.transient_controls
  l.choose(ctl.type,'fixed');ctl.time_step_size.set_state(h)
  a.solution.methods.multiphase_numerics.advanced_stability_controls.equation_order.solve_exp_vof_at_end.set_state(True)
  l.demand(sol,'tana_dp2_resume');l.demand(sol,'tana_dp2_step_trace_on')
  l.choose(ctl.type,'userdefinedfunction');ctl.udf_hook.set_state('dp_adaptive_dt::'+l.lib)
  ctl.time_step_count.set_state(1);ctl.max_iter_per_time_step.set_state(90)
  mp=a.solution.methods.spatial_discretization.discretization_scheme['mp'];mp.set_state('geo-reconstruct')
  assert mp.get_state()=='geo-reconstruct'
  assert f'R1_P2_{pitch}mm; RESUMED accepted' in (ss/'native.trn').read_text(errors='ignore')
 tune.apply(sol,mode,ss)
 return Lease(),t,i
l.session=attach
failed=set()
assert all(job.startswith('j')==sys.argv[2].startswith('j') for job in sys.argv[2:])
try:
 for job in sys.argv[2:]:
  if (job=='tight' and 'both' in failed) or (job=='jstrict' and 'jac' in failed):
   print('SKIPPED stricter repeat after failure',job,flush=True)
   continue
  mode=job.split('-')[0]
  d=r/(job+str(pitch));d.mkdir()
  cfg=l.read(b/'settings.json');cfg['max_retries']=0
  print('BEGIN',job,pitch,time.ctime(),flush=True)
  try:
   status=l.run(d,cfg,nr,True,local_steps=steps);assert status=='target'
  except l.StepFailure:
   failed.add(job)
   print('REJECTED',job,pitch,flush=True)
   traceback.print_exc()
   continue
  l.verify(d,l.read(d/'current.json'))
  print('VERIFIED',job,pitch,time.ctime(),flush=True)
finally:
 if sol:sol.exit(timeout=20,timeout_force=True,wait=12)
