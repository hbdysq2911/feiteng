"""2ddp transient test, one process per mode and spacing. Never advances the reference input in-place."""
import sys,os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from model import *
from time import perf_counter as now
import re,time
mode=sys.argv[1];n=int(sys.argv[2]);count=int(sys.argv[3]);restart='resume' in sys.argv
if '--isolated' in sys.argv:r=r/'isolated'
assert n in (2,3) and mode in ('adapt','plain','ref')
prior12=s.parent/'stage12'
base=prior12/('I2' if n==2 else 'D3')
store=base if mode=='ref' else s/f'Path{n}'
if mode!='ref':
 spec=get(store/'planar.json')
 assert spec==dict(cells={2:139442,3:153168}[n],faces={2:728,3:767}[n],lib=f'dp2r{n}',pitch=n,signature=72041+n*100)
 code=rd(base/'engine.py')
 code=sub(code,next(t for t in code.splitlines() if t.startswith('assert (pitch,')),'assert (pitch,nc,nw,lib,signature)=='+repr(tuple(spec[k] for k in ('pitch','cells','faces','lib','signature'))))
 if not (store/'engine.py').exists():put(store/'engine.py',code)
 else:assert rd(store/'engine.py').strip()==code.strip()
sys.path[:0]=[str(store),str(base),str(prior12/'amr')]
import engine as L
import iteration_control as ctl
from leaf2 import read,totals,compare,np,h5py,span,require,pair
from track13 import marks,audit_switch
d=r/(mode+str(n)+('r' if restart else ''));q=store/'base/seeded'
if restart:q=r/(mode+str(n))/'step104'
def staged(q,g,m,label):
 b=d/label
 for src,dst in zip(pair(q),pair(b)):
  require(not dst.exists(),'existing mark');shutil.copyfile(src,dst)
 raw=np.zeros(g['N'],np.int8);raw[g['active']]=m
 with h5py.File(pair(b)[1],'r+') as f:
  fields=f['results/1/phase-1/cells/SV_UDM_I']
  for k in list(fields):
   obj=fields[k];z=raw[span(obj)]
   if not z.any() and not obj[:,19].any():continue
   arr=obj[:];arr[:,19]=z
   attrs=dict(obj.attrs);del obj;del fields[k]
   clone=fields.create_dataset(k,data=arr,compression='gzip',compression_opts=1,chunks=(min(4096,len(arr)),arr.shape[1]))
   for k2,val in attrs.items():clone.attrs[k2]=val
   del arr,clone
 check=audit_switch(g,read(b,True));require(check['pass_state'],'staging altered fields')
 return b
def select(obj,opt):
 names=[x for x in obj.allowed_values() if x.lower().replace(' ','-').replace('_','-')==opt]
 require(bool(names),'missing setting '+opt);obj.set_state(names[0])
def switch(sol,ss,g,ctrl,stats,label='switched'):
 start=now();a=sol.settings;ad=a.mesh.adapt
 select(ad.set.adaption_method,'hanging-node')
 ad.set.maximum_refinement_level.set_state(1);ad.geometry.reconstruct_geometry.set_state(False)
 regs=a.solution.cell_registers
 for tag,idx in [('b13_mark',1),('b13_remove',3)]:
  if tag not in regs.get_object_names():regs.create(name=tag)
  reg=regs[tag];select(reg.type.option,'field-value');f=reg.type.field_value
  select(f.field,'udm-19');select(f.derivative.option,'none');select(f.scaling.option,'none');select(f.option.option,'in-range')
  f.option.in_range.value1.set_state(idx-.49);f.option.in_range.value2.set_state(idx+.49)
 ad.manual_refinement_criteria.set_state('b13_mark')
 ad.manual_coarsening_criteria.set_state('b13_remove')
 tr=ss/'native.trn';off=tr.stat().st_size;ad.list_adaption_cells()
 for _ in range(140):
  with tr.open('rb') as h:h.seek(off);txt=h.read().decode(errors='ignore')
  if re.search(r'marked for both\s*:\s*\d+',txt):break
  time.sleep(.03)
 for key,num in [('refinement',ctrl['refine']),('coarsening',ctrl['coarsen']),('both',0)]:
  got=re.findall('marked for '+key+r'\s*:\s*(\d+)',txt)
  require(len(got)==1 and int(got[0])==num,'AMR selection mismatch '+str((key,num,got))+' '+txt[-500:])
 L.demand(sol,'dp_before_adapt');ts=now();ad.adapt_mesh();stats['native_s']=now()-ts
 require(L.stamp(sol)==(g['t'],g['step']),'clock changed')
 out=ss/label;a.file.write_case_data(file_name=pair(out)[0].as_posix())
 h=read(out,True);stats['audit']=audit_switch(g,h)
 if not (g['par']>=0).any():stats['first_partition']=compare(g,h)
 stats['cells']=len(h['V']);L.emit(ss/(label+'.json'),stats)
 require(stats['audit']['pass_state'] and len(h['V'])==len(g['V'])+3*(ctrl['refine']-ctrl['coarsen']//4),'AMR audit')
 L.demand(sol,'tana_dp2_resume');L.demand(sol,'tana_dp2_step_trace_on')
 require(L.stamp(sol)==(g['t'],g['step']),'rebind clock')
 stats['switch_s']=now()-start
 L.emit(ss/(label+'.json'),stats);print('AMR',stats['cells'],stats['native_s'],stats['switch_s'],stats['audit'],flush=True)
 return h
def rebind(sol,seed,dt):
 # Same-session update of only the data on its current, exactly matching topology.
 sol.settings.file.read_data(file_name=pair(seed)[1].as_posix())
 c=sol.settings.solution.run_calculation.transient_controls
 L.choose(c.type,'fixed');c.time_step_size.set_state(dt)
 L.demand(sol,'tana_dp2_resume');L.demand(sol,'tana_dp2_step_trace_on')
 L.choose(c.type,'userdefinedfunction');c.udf_hook.set_state('dp_adaptive_dt::'+L.lib)
 c.time_step_count.set_state(1);c.max_iter_per_time_step.set_state(90)
 return L.stamp(sol)
def probe(sol,ss,p,g,dt):
 """Disposable same-time extension and retraction of a band in the pure liquid. No time advance."""
 origin=g;rows=[]
 def zone(xy):
  x,y=(xy*1000).T
  return (y>2.65)&(y<3.15)&(np.abs(x)<n/2+1.)
 for label in ('expand','retract'):
  start=now();m=np.zeros(len(g['X']),np.int8)
  if label=='expand':
   m[(g['par']<0)&zone(g['X'])]=1
   old_n=int((m==1).sum());assert old_n>0
  else:
   k=np.flatnonzero(g['par']>=0)
   fam=k[np.argsort(g['par'][k])].reshape(-1,4)
   m[fam[zone(g['X'][fam].mean(1))]]=3
   assert int((m==3).sum())==4*old_n
  assert np.all(g['zone'][m>0]==206) and not g['A'][m>0].any() and not g['B'][m>0].any()
  mi={'refine':int((m==1).sum()),'coarsen':int((m==3).sum())}
  info=dict(phase=label,mark=mi);rows.append(info)
  seed=staged(p,g,m,label+'-mark')
  info['staging_s']=now()-start
  b=now();assert rebind(sol,seed,dt)==(g['t'],g['step'])
  info['reload_s']=now()-b;L.emit(d/'probe.json',rows)
  g=switch(sol,ss,g,mi,info,label)
  p=ss/label
  info['elapsed_s']=now()-start
  L.emit(d/'probe.json',rows)
 assert len(g['A'])==len(origin['A'])
 info['roundtrip']=audit_switch(origin,g)
 L.emit(d/'probe.json',rows)
 print('EXTRA ROUNDTRIP',info['roundtrip'],flush=True)
def close(sol):
 try:sol.settings.file.stop_transcript()
 finally:sol.exit(timeout=20,timeout_force=True,wait=12)
def run():
 L.provenance();d.mkdir();p=q;sol=None
 ts=now();g=read(p,True);start=now();start_epoch=time.time();rows=[];changes=[]
 dt=1.5625e-8 if not restart else get(p.parent/'result.json')['steps'][-1]['dt_s']
 stat=dict(epoch=start_epoch,mode=mode,pitch=n,initial=totals(g),input_read_s=start-ts,steps=rows,sessions=changes,nodes=2)
 def record():L.emit(d/'result.json',stat)
 record()
 try:
  for it in range(count):
   tic=now();t=g['t'];i=g['step'];mi={};pm=0.
   if mode=='adapt':
    a=now();m,mi=marks(g,n);pm=now()-a
    require(not mi['late'],'coarse front intrusion')
   change=mi.get('refine',0)+mi.get('coarsen',0)>0
   if sol is None or change:
    reopen=sol is None
    if reopen:ss=d/f'session{i}'
    info=dict(step=i,mark=mi);changes.append(info);record()
    a=now();seed=staged(p,g,m,f'mark{i}') if change else p
    info['staging_s']=now()-a;a=now()
    if reopen:sol,tt,j=L.session(ss,seed,dt,2,False)
    else:tt,j=rebind(sol,seed,dt)
    require((tt,j)==(t,i),'session changed clock')
    info['open_s']=now()-a;record()
    if change:g=switch(sol,ss,g,mi,info,f'switched{i}');record()
    ctl.apply(sol,ss,*([i] if n==2 else []))
    info['control']=ctl.read(sol);info['scheme']=sol.settings.solution.methods.spatial_discretization.discretization_scheme['mp'].get_state()
    info['coupling']=sol.settings.solution.methods.p_v_coupling.flow_scheme.get_state()
    require(info['coupling'].lower()=='piso' and info['scheme']=='geo-reconstruct','unexpected solver settings')
    record()
   elif n==2 and i==101:ctl.apply(sol,ss,i)
   ctl.check(sol,*([i] if n==2 else []))
   a=now();ts=time.time();row=L.take(sol,ss,t,i,90);row['solve_epoch']=ts;row['mark']=mi;row['plan_s']=pm
   p=d/('step'+str(i+1));b=now();L.save(sol,p);row['save_s']=now()-b
   b=now();del g;g=read(p,True);row['read_s']=now()-b
   require(g['step']==i+1 and abs(g['t']-row['time_s'])<1e-13,'stored clock')
   z=g['zone'];w0=g['W'];mask=z==206
   row.update(totals=totals(g),pit_outside_m2=float(g['V'][mask]@g['A'][mask]),pmax_Pa=float(np.max(g['flow_P'][z!=125])+101325),delta_max_m=float(w0[:,0].max()),qfilm_W_m=float(g['length']@w0[:,15]))
   for k in [35,38,39]:
    idx=g['wall_zone']==k;row[f'Tw{k}_K']=float(np.average(w0[idx,16],weights=g['length'][idx]))
   np.savez_compressed(d/f'wall{i+1}.npz',step=i+1,time_s=g['t'],wall_zone=g['wall_zone'],wall_xyz_m=g['wall_X'],length_m=g['length'],udm20_48=w0.T.copy())
   row['accepted_s']=now()-a;row['loop_s']=now()-tic;rows.append(row);stat['elapsed_s']=now()-start;record()
   dt=row['dt_s']
   print('accepted',i+1,'it',row['iterations'],'solve',row['solve_s'],'total',row['accepted_s'],'dt',row['dt_s'],'Pmin',row['pabs_min_Pa'],flush=True)
  if restart and mode=='adapt':
   try:probe(sol,ss,p,g,dt)
   except Exception:
    import traceback
    (d/'probe-failed.txt').write_text(traceback.format_exc(),encoding='utf8')
    print('Extra no-advance transfer test failed. Inspect probe-failed.txt',flush=True)
 finally:
  if sol is not None:close(sol)
 stat['with_close_s']=now()-start;record()
if __name__=='__main__':run()
