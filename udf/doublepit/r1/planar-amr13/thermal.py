import sys,os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
"""Prepare only the all-liquid CHT segment on the R1 grid. No UDF loaded during preheat."""
from pathlib import Path
import os,sys,json,re,hashlib
import h5py,numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import ansys.fluent.core as pf
pf.utils.search=lambda *a,**k:[]
w=Path(__file__).resolve().parents[2]; root=w/'runs/stage13';base=w.parents[1]/'08_Releases/DoubleB6/v6.1'
def sh(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def start(d,dim):
 return pf.launch_fluent(fluent_path=str(Path(os.environ['AWP_ROOT251'])/'fluent/ntbin/win64/fluent.exe'),product_version='25.1',dimension=dim,precision='double',processor_count=2,mode='solver',ui_mode='no_gui',cwd=str(d),start_timeout=180,start_transcript=False,start_watchdog=False)
def settings(dim,p):
 text=(base/f'Fluent{dim}D/model.set').read_text('utf8')
 text=re.sub(r'\(mass-transfer \(2 3 \(user-defined "tana_dp\d_transfer::dp\db6"\)\)\)','(mass-transfer)',text)
 text=re.sub(r'^\(udf/.*\n','',text,flags=re.M)
 text=re.sub(r'^\(source-terms \(energy .*\n','(source-terms)\n',text,flags=re.M)
 text=re.sub(r'^\(q \(profile "udf".*\n','(q (constant . 0) (profile "" ""))\n',text,flags=re.M)
 text=re.sub(r'^\((flow-time|time-step|number-of-iterations) [^\n]*',r'(\1 0)',text,flags=re.M)
 text=text.replace('(udm/n-udm 72)','(udm/n-udm 0)')
 assert '::dp' not in text and '@RUN@' not in text
 p.write_text(text,encoding='utf8')
def clock(s):return [s.scheme_eval.scheme_eval("(rpgetvar '"+k+")") for k in ['flow-time','time-step']]
def run(tag,name):
 grid=root/tag;dim=json.loads((grid/'mesh.json').read_text())['dimension'];d=root/name;d.mkdir()
 settings(dim,d/'thermal.set')
 import shutil
 s=start(d,dim)
 try:
  a=s.settings; a.file.start_transcript(file_name=(d/'thermal.trn').as_posix())
  s.tui.define.user_defined.auto_compile_compiled_udfs('no')
  import native
  if not (grid/'grid.cas.h5').exists():
   assert sh(grid/'grid.msh')==json.loads((grid/'mesh.json').read_bytes())['sha256']
   a.file.read_mesh(file_name=(grid/'grid.msh').as_posix())
   s.tui.mesh.check();s.tui.mesh.quality()
   a.file.write_case(file_name=(grid/'grid.cas.h5').as_posix())
   shutil.copyfile(d/'thermal.trn',grid/'mesh.trn')
   native.readback(grid,2)
  else:a.file.read_case(file_name=(grid/'grid.cas.h5').as_posix())
  from zone_settings import bind
  target=d/'thermal.set';target.write_text(bind(target.read_text('utf8'),grid),encoding='utf8')
  spec=json.loads((grid/'topology.json').read_bytes())
  assert [spec['faces'][u]['id'] for u in ('kengbi','kengnei1','kengnei2')]==[35,38,39]
  a.file.read_settings(file_name=(d/'thermal.set').as_posix())
  walls=a.setup.boundary_conditions.wall
  sol=a.solution;init=sol.initialization
  print('clock',clock(s),'equations',sol.controls.equations.get_state(),'init',init.initialization_type.get_state(),flush=True)
  print('wall',str(walls['kengbi'].get_state())[:1800],flush=True)
  print('heat',str(walls['heatsource'].get_state())[:1150],flush=True)
  print('flow',sol.run_calculation.transient_controls.get_state(),flush=True)
  print('init',str(init.get_state())[:1050],flush=True)
  for n in ('kengbi','kengnei1','kengnei2'):
   th=walls[n].phase['mixture'].thermal.thermal_condition
   print('coupling',n,th.allowed_values(),flush=True)
   th.set_state('Coupled')
   assert th.get_state().lower()=='coupled'
  assert walls['heatsource'].phase['mixture'].thermal.heat_flux.value.get_state()==50000
  sol.controls.equations.set_state({'flow':False,'mp':False,'temperature':True})
  print('active',sol.controls.equations.get_state(),flush=True)
  c=sol.run_calculation.transient_controls
  c.time_step_size.set_state(.001);c.time_step_count.set_state(1);c.max_iter_per_time_step.set_state(40)
  sol.run_calculation.reporting_interval.set_state(1)
  sol.controls.under_relaxation['temperature'].set_state(1.)
  sol.monitor.residual.options.print.set_state(True)
  sol.monitor.residual.equations['energy'].absolute_criteria.set_state(1.e-12)
  init.defaults['temperature'].set_state(373.15)
  init.standard_initialize()
  def copper():
   init.patch.calculate_patch(domain='mixture',cell_zones=['cu'],registers=[],variable='temperature',reference_frame='Relative to Cell Zone',use_custom_field_function=False,value=378.15)
  def snap(name):
   a.file.write_case_data(file_name=(d/(name+'.cas.h5')).as_posix())
   with h5py.File(d/(name+'.dat.h5')) as data,h5py.File(d/(name+'.cas.h5')) as case:
    z=case['meshes/1/cells/zoneTopology']
    temp=data['results/1/phase-1/cells/SV_T']
    T=np.zeros(sum(map(len,temp.values())))
    for v in temp.values(): T[int(v.attrs['minId'][0])-1:int(v.attrs['maxId'][0])]=v[:].reshape(-1)
    print('T',name,clock(s),flush=True)
    liquids=[]
    for k,i,j in zip(z['id'][:],z['minId'][:],z['maxId'][:]):
     q=T[int(i)-1:int(j)]
     print(k,q.min(),q.max(),flush=True)
     if k==125:
      if name in ('initial','reset'):assert np.max(abs(q-378.15))<1.e-9
     else:
      if name=='initial':assert np.max(abs(q-373.15))<1.e-9
      liquids.append(q)
    return np.concatenate(liquids)
  copper();snap('initial')
  with h5py.File(d/'initial.cas.h5') as c:
   top=c['meshes/1/faces/zoneTopology']
   idx={int(i):np.arange(int(a)-1,int(b)) for i,a,b in zip(top['id'][:],top['minId'][:],top['maxId'][:])}
   ids=np.concatenate([idx[i] for i in (35,38,39)])
  def measurements():
   tmp=d/'wall_probe.dat.h5'
   a.file.write_data(file_name=tmp.as_posix())
   arr=np.full(len(ids),np.nan)
   with h5py.File(tmp) as h:
    for q in h['results/1/phase-1/faces/SV_T'].values():
     start=int(q.attrs['minId'][0])-1
     sel=(ids>=start)&(ids<start+len(q))
     if sel.any():arr[sel]=q[:].reshape(-1)[ids[sel]-start]
   assert np.isfinite(arr).all() and arr.size==json.loads((grid/'mesh.json').read_text())['wall_faces']
   tmp.unlink()
   return arr
  print('wall',measurements().shape,flush=True)
  T=[]
  for j in range(100):
   sol.run_calculation.calculate()
   t,idx=clock(s)
   assert abs(t-.001*(j+1))<1.e-10 and idx==j+1
   T.append(measurements())
   print('thermal accepted',j+1,'wall min/avg/max',*map(float,(T[-1].min(),T[-1].mean(),T[-1].max())),flush=True)
   if (j+1)%10==0:print('heated',j+1,flush=True)
   if j==0:print('step1',T[-1].min(),T[-1].max(),flush=True)
  np.savez_compressed(d/'wall.npz',temperature=np.array(T),time_s=.001*np.arange(1,101))
  liquid=snap('heated')
  copper()
  reset=snap('reset')
  assert np.array_equal(liquid,reset)
  print('PASS 100 ms copper reset, max liquid change',np.max(np.abs(liquid-reset)),flush=True)
 finally:s.exit(timeout=20,timeout_force=True,wait=12)
if __name__=='__main__':run(*sys.argv[1:])
