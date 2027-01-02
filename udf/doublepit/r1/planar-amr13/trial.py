"""Local Fluent verification on new, isolated directories. Never starts on an unheated grid."""
import os,sys
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from thermal import *
from zone_settings import bind
import shutil,time
src=Path(__file__).resolve().parent
def choose(obj,arg):
 for name in obj.allowed_values():
  if re.sub('[^a-z]','',name.lower())==arg:
   obj.set_state(name);assert obj.get_state()==name;return
 raise ValueError((arg,obj.allowed_values()))
def dense(group):
 arr=np.full(max(int(v.attrs['maxId'][0]) for v in group.values()),np.nan)
 for v in group.values():arr[int(v.attrs['minId'][0])-1:int(v.attrs['maxId'][0])]=v[:].reshape(-1)
 return arr
def align(dat,target):
 shutil.copyfile(dat,target)
 with h5py.File(target,'r+') as f:
  mix=f['results/1/phase-1/cells'];vap=f['results/1/phase-3/cells']
  frac=dense(vap['SV_VOF']);rho=dense(mix['SV_DENSITY'])
  mask=np.isfinite(frac);ids=np.nonzero(mask)[0]
  print('seed',len(ids),np.nanmin(frac),np.nanmax(frac),'mixed',sum((frac>0)&(frac<1)),'density',np.nanmin(rho),flush=True)
  assert np.nanmin(frac)>=-1.e-9 and np.nanmax(frac)>.999 and np.nanmax(frac)<1.0000001
  np.testing.assert_allclose(rho[ids],998.2*(1.-frac[ids])+.5542*frac[ids],rtol=1.e-7,atol=1.e-7)
  for k in ['SV_DENSITY_M1','SV_DENSITY_M2']:
   if k not in mix:continue
   for v in mix[k].values():
    sl=slice(int(v.attrs['minId'][0])-1,int(v.attrs['maxId'][0]))
    a=v[:];x=a.reshape(-1); sel=np.isin(np.arange(sl.start,sl.stop),ids)
    x[sel]=rho[sl][sel];v[...]=a
  np.testing.assert_allclose(dense(vap['SV_VOF_M1'])[ids],frac[ids],rtol=0.,atol=1.e-12)
def run(tag,heat,name,dt=1.25e-7,steps=3,autodt=True,adapt=False):
 dt=float(dt);steps=int(steps);autodt=bool(int(autodt));adapt=bool(int(adapt))
 g=root/tag;h=root/heat;d=root/name
 assert (h/'reset.dat.h5').exists()
 meta=json.loads((g/'mesh.json').read_text());dim=meta['dimension']
 package=src/meta['model'];cfg=json.loads((package/'config.json').read_text());lib=cfg['lib'];pre=cfg['prefix']
 d.mkdir()
 for x in ['legacy_redirect','fields','reports','tmp']:(d/x).mkdir()
 path=package/json.loads((package/'build_index.json').read_text())['double']
 receipt=json.loads((path/'build_receipt.json').read_text())
 for fn,x in receipt['source_sha256'].items():assert sh(package/'source'/fn)==x==sh(path/'src'/fn)
 for mode,x in receipt['dll_sha256'].items():assert sh(path/'win64'/mode/'libudf.dll')==x
 shutil.copytree(path,d/lib,ignore=shutil.ignore_patterns("*.obj","resolve.exe",".sconsign.dblite"))
 setup=bind((package/'model.set').read_text(encoding='utf8'),g).replace('@RUN@',d.as_posix())
 for hook,fn in [('adjust','update'),('execute-at-end','commit')]:
  setup=setup.replace(f'(udf/{hook}-fcns ())',f'(udf/{hook}-fcns ("{pre}_{fn}::{lib}"))')
 (d/'model.set').write_text(setup,encoding='utf8')
 meta.update(preheat=heat,reset_case=sh(h/'reset.cas.h5'),reset_data=sh(h/'reset.dat.h5'),lib=receipt,dt=dt,steps=steps,auto=autodt,adapt=adapt,threads=2)
 (d/'inputs.json').write_text(json.dumps(meta,indent=2))
 os.environ.update(TMP=str(d/'tmp'),TEMP=str(d/'tmp'))
 s=start(d,dim)
 try:
  a=s.settings;sol=a.solution;e=s.scheme_eval.scheme_eval;u=s.tui.define.user_defined
  def demand(key):u.execute_on_demand(json.dumps(key+'::'+lib))
  def dump(name):
   demand('dp_sync')
   a.file.write_case_data(file_name=(d/(name+'.cas.h5')).as_posix())
   print('saved',name,clock(s),flush=True)
  a.file.start_transcript(file_name=(d/'native.trn').as_posix())
  u.auto_compile_compiled_udfs('no')
  a.file.convert_hanging_nodes_during_read.set_state(False)
  a.file.read_case(file_name=(h/'reset.cas.h5').as_posix())
  u.user_defined_memory(72)
  a.file.read_settings(file_name=(d/'model.set').as_posix())
  a.file.read_data(file_name=(h/'reset.dat.h5').as_posix())
  print('SETTINGS',clock(s),e("(rpgetvar 'udm/n-udm)"),sol.controls.equations.get_state(),flush=True)
  assert abs(clock(s)[0]-.1)<1e-12 and clock(s)[1]==100
  sol.controls.equations.set_state({'flow':True,'mp':True,'temperature':True})
  zones=a.setup.cell_zone_conditions.fluid
  assert set(zones.get_object_names())=={'liuti','aokeng1','aokeng2'}
  for k in zones.get_object_names():
   zones[k].phase['phase-1'].sources.enable.set_state(False)
   dest=zones[k].phase['phase-2'].sources
   val={'enable':True,'terms':{'mass':[{'option':'udf','udf':pre+'_film_vapor::'+lib}]}}
   dest.set_state(val);assert val==dest.get_state()
  met=sol.methods;choose(met.p_v_coupling.flow_scheme,'piso')
  met.p_v_coupling.neighbor_correction_itr_count.set_state(2)
  sch=met.spatial_discretization.discretization_scheme
  choose(sch['pressure'],'modifiedbodyforceweighted');choose(sch['mp'],'compressive')
  met.multiphase_numerics.advanced_stability_controls.equation_order.solve_exp_vof_at_end.set_state(False)
  met.multiphase_numerics.advanced_stability_controls.p_v_coupling.rhie_chow_flux.low_order_rhie_chow.set_state(True)
  for key,val in [('pressure',.6),('mom',.7),('temperature',.35)]:sol.controls.under_relaxation[key].set_state(val)
  assert sol.controls.advanced.expert.linearized_mass_transfer_udf.get_state()
  ctl=sol.run_calculation;c=ctl.transient_controls;choose(c.type,'fixed')
  c.time_step_size.set_state(dt);c.time_step_count.set_state(1);c.max_iter_per_time_step.set_state(90)
  ctl.reporting_interval.set_state(1)
  res=sol.monitor.residual;res.options.print.set_state(True)
  res.equations['continuity'].absolute_criteria.set_state(.00001);res.equations['energy'].absolute_criteria.set_state(1.e-13)
  demand('dp_seed_targets')
  funcs=a.results.custom_field_functions
  for domain,variable,slot in [('phase-2','mp',63),('mixture','pressure',62),('mixture','temperature',60)]:
   key='r1_seed_'+str(slot)
   if key not in funcs.get_object_names():funcs.create(name=key,custom_field_function=f'udm_{slot}')
   sol.initialization.patch.calculate_patch(domain=domain,cell_zones=['aokeng1','aokeng2','liuti'],registers=[],variable=variable,reference_frame='Relative to Cell Zone',use_custom_field_function=True,custom_field_function_name=key,value=0.)
  a.file.write_data(file_name=(d/'patched.dat.h5').as_posix())
  align(d/'patched.dat.h5',d/'synced.dat.h5')
  a.file.read_data(file_name=(d/'synced.dat.h5').as_posix())
  for hook,fn in [('adjust','update'),('execute-at-end','commit')]:e(f"(rpsetvar 'udf/{hook}-fcns (list \"{pre}_{fn}::{lib}\"))")
  demand(pre+'_start');demand(pre+'_step_trace_on')
  dump('seeded')
  def userdt():
   print('dt modes',c.type.allowed_values(),flush=True)
   choose(c.type,'userdefinedfunction')
   print('UDF dt',c.get_state(),flush=True)
   c.udf_hook.set_state('dp_adaptive_dt::'+lib)
   c.time_step_count.set_state(1);c.max_iter_per_time_step.set_state(90)
   print('dt enabled',c.get_state(),flush=True)
  if autodt:userdt()
  def hooks():
   for hook,fn in [('adjust','update'),('execute-at-end','commit')]:
    now=e(f"(rpgetvar 'udf/{hook}-fcns)")
    print('hook',hook,now,flush=True);assert list(now)==[pre+'_'+fn+'::'+lib]
  hooks()
  def advance(j):
   old=clock(s);t0=time.perf_counter();ctl.calculate();cost=time.perf_counter()-t0
   t,n=clock(s)
   demand(pre+'_report')
   assert n==old[1]+1 and t>old[0]
   path=d/'native.trn'
   for _ in range(55):
    text=path.read_text(errors='ignore')
    if f'[PM-ACCEPTED-DT] step={n} ' in text:break
    time.sleep(.05)
   segment=text.split('Updating solution at time level N...')[-1]
   r=re.findall(r'\[PM-ACCEPTED-DT\] step='+str(n)+r' pabs_min_Pa=(\S+) joint_raw_Co=(\S+)',segment)
   conv=re.findall(r'!\s*(\d+)\s+solution is converged',segment)
   it=re.findall(r'(?m)^\s*(\d+)\s+[-+.\d]+[eE][+-]\d+\s+',segment)
   print('advance',n,t,t-old[0],cost,r,conv,it[-1:],flush=True)
   if not r or not conv or not it or it[-1]!=conv[-1] or float(r[-1][0])<=0 or float(r[-1][1])>.9:raise ValueError('step failed acceptance')
   dump('step'+str(n))
  for j in range(steps):advance(j)
  if False:
   last=clock(s);nm='step'+str(last[1])
   if adapt:
    import adapt_mesh
    nm=adapt_mesh.execute(s,d,nm,demand)
   a.file.read_case(file_name=(d/(nm+'.cas.h5')).as_posix())
   a.file.read_data(file_name=(d/(nm+'.dat.h5')).as_posix())
   assert clock(s)==last
   demand(pre+'_resume');demand(pre+'_step_trace_on')
   advance(steps)
  print('NATIVE RUN OK',flush=True)
 finally:s.exit(timeout=20,timeout_force=True,wait=12)
if __name__=='__main__':run(*sys.argv[1:])
