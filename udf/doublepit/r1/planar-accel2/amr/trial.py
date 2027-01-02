"""Static-vs-refined one accepted interval, same case/data and solver process. Diagnostic only."""
from pathlib import Path
import sys,os,gc,traceback
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from cycle import *
from display8 import configure
import ansys.fluent.core as pf
orig=pf.launch_fluent
def hide(*a,**kw):
 kw['ui_mode']='hidden_gui'
 return orig(*a,**kw)
pf.launch_fluent=hide
def reload(s,q,t,i,dt):
 a=s.settings;cas,dat=pair(q)
 a.file.convert_hanging_nodes_during_read.set_state(False)
 a.file.read_case(file_name=cas.as_posix());a.file.read_data(file_name=dat.as_posix())
 require(L.stamp(s)==(t,i),'reload clock mismatch')
 for hook,fn in [('adjust','update'),('execute-at-end','commit')]:
  require(list(s.scheme_eval.scheme_eval(f"(rpgetvar 'udf/{hook}-fcns)"))==[f'tana_dp2_{fn}::{L.lib}'],'hook '+hook)
 ctl=a.solution.run_calculation.transient_controls
 L.choose(ctl.type,'fixed');ctl.time_step_size.set_state(dt)
 a.solution.methods.multiphase_numerics.advanced_stability_controls.equation_order.solve_exp_vof_at_end.set_state(True)
 L.demand(s,'tana_dp2_resume');L.demand(s,'tana_dp2_step_trace_on')
 L.choose(ctl.type,'userdefinedfunction');ctl.udf_hook.set_state('dp_adaptive_dt::'+L.lib)
 ctl.time_step_count.set_state(1);ctl.max_iter_per_time_step.set_state(90)
 mp=a.solution.methods.spatial_discretization.discretization_scheme['mp'];mp.set_state('geo-reconstruct')
 require(mp.get_state()=='geo-reconstruct','VOF scheme')
def settings(s):
 sol=s.settings.solution
 return dict(methods=sol.methods.get_state(),controls=sol.run_calculation.transient_controls.get_state(),relax=[float(s.scheme_eval.scheme_eval("(rpgetvar '"+k+"/relax)")) for k in ['temperature','pressure','mom']],criteria=[float(sol.monitor.residual.equations[k].absolute_criteria.get_state()) for k in ['continuity','x-velocity','y-velocity','energy']])
def one(s,d,t,i,key):
 start=now();row=L.take(s,d,t,i,90);row['grid']=key
 out=d/(key+'101')
 ts=now();L.save(s,out);row['save_s']=now()-ts
 ts=now();g=read(out,True);row['read_s']=now()-ts
 require(g['step']==i+1 and abs(g['t']-row['time_s'])<1.e-13,'stored clock')
 row['totals']=totals(g);row['cells']=len(g['zone'])
 z=g['zone'];x=g['X'];wall=g['W']
 row.update(pit_outside_m2=float(g['V'][z==206]@g['A'][z==206]),pmax_Pa=float(np.max(g['flow_P'][z!=125])+101325),delta_max_m=float(wall[:,0].max()),qfilm_W_m=float(g['length']@wall[:,15]))
 for k in [35,38,39]:
  idx=g['wall_zone']==k;row[f'Tw{k}_K']=float(np.average(wall[idx,16],weights=g['length'][idx]))
 np.savez_compressed(d/(key+'_wall.npz'),step=i+1,time_s=g['t'],grid=key,wall_zone=g['wall_zone'],wall_xyz_m=g['wall_X'],length_m=g['length'],udm20_48=wall.T.copy())
 np.savez_compressed(d/(key+'_fields.npz'),step=i+1,time_s=g['t'],grid=key,T_K=g['T'],alpha_v=np.where(z==125,np.nan,g['A']),x_m=x,area_m2=g['V'],zone=z)
 row['elapsed_s']=now()-start
 L.emit(d/(key+'.json'),row);print('SOLVE',key,row,flush=True);return row
def trial(tag):
 d=R/f'{tag}{n}';metadata=L.read(V/f'plan{n}.json');q=R/f'marked{n}';dt=1.5625e-8
 require(not d.exists() and [L.sha(f) for f in pair(q)]==metadata['uid'],'new run and checked input required')
 fp=L.provenance();t0=now();s,t,i=L.session(d,q,dt,2,True)
 info=dict(prepare_s=now()-t0,step=i,time=t,nodes=2,plan=metadata,code=fp)
 def record():L.emit(d/'trial.json',info)
 try:
  configure(s,d,False);info['initial_settings']=settings(s);record()
  info['static']=one(s,d,t,i,'static');record()
  ts=now();reload(s,d/'input',t,i,dt);configure(s,d,False);info['reload_s']=now()-ts;record()
  require(settings(s)==info['initial_settings'],'numerics differ before adaptation')
  start=now();ad=setup(s);info['criteria_s']=now()-start;record()
  info['native_s']=change(s,d,ad,True,metadata['marked']);record()
  require(L.stamp(s)==(t,i),'clock changed on adaptation')
  ts=now();out=d/'refined100';s.settings.file.write_case_data(file_name=pair(out)[0].as_posix())
  info['save_s']=now()-ts;record()
  ts=now();before=read(q);after=read(out)
  info['audit']=compare(before,after);info['audit_s']=now()-ts;record()
  print('AUDIT',info['audit'],flush=True)
  require(info['audit']['pass_state'],'state mismatch')
  require(info['audit']['changed']==metadata['marked'],'unexpected changed count')
  del before,after;gc.collect()
  ts=now();L.demand(s,'tana_dp2_resume');L.demand(s,'tana_dp2_step_trace_on')
  require(L.stamp(s)==(t,i),'rebind clock mismatch')
  info['rebind_s']=now()-ts;info['switch_s']=now()-start;record()
  info['refined_settings']=settings(s);record()
  require(info['initial_settings']==info['refined_settings'],'numerics changed on adaptation')
  info['refined']=one(s,d,t,i,'refined');record()
  require(abs(info['refined']['time_s']-info['static']['time_s'])<1.e-13 and abs(info['refined']['dt_s']-info['static']['dt_s'])<1.e-18,'different timestep')
  info['delta']=compare(read(d/'static101',True),read(d/'refined101',True),evolved=True)
  info['ratio_solve']=info['static']['solve_s']/info['refined']['solve_s']
  info['ratio_cycle']=info['static']['elapsed_s']/info['refined']['elapsed_s']
  info['ratio_with_switch']=info['static']['elapsed_s']/(info['refined']['elapsed_s']+info['switch_s']+metadata['plan_s'])
  record();print('TRIAL DONE',info['ratio_solve'],info['ratio_cycle'],info['ratio_with_switch'],flush=True)
 except BaseException:
  info['error']=traceback.format_exc();record();raise
 finally:
  try:s.settings.file.stop_transcript()
  finally:s.exit(timeout=20,timeout_force=True,wait=12)
if __name__=='__main__':trial(sys.argv[2])
