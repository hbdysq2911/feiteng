"""Native Fluent AMR diagnostic on disposable copies of preheated planar cases. Never arm fixed-sized shared buffers."""
from pathlib import Path
import sys,json,time,shutil,re
S=Path(__file__).resolve().parent;W=S.parents[2];R=W/'runs/stage12/amr';V=W/'validation/stage12/amr'
n=int(sys.argv[1]);P=S.parents[1]/'stage11'/f'P{n}'
sys.path[:0]=[str(S),str(P)]
import engine as L
from leaf2 import *
from time import perf_counter as now
def plan(g):
 X=g['X']*1000;x,y=X.T
 w=np.zeros(len(x),bool);w[g['owner']]=True
 i,j=g['edges'];guard=w|(g['A']!=0)|(g['B']!=0)
 for _ in range(4):
  m=guard.copy();guard[i[m[j]]]=True;guard[j[m[i]]]=True
 # Leading band spanning both pit mouths, sufficiently far above every heated face.
 front=(g['A']>0)|(g['B']>0)
 top=max(0.,float(y[front].max()))
 width=max(n/2+.5,float(abs(x[front]).max()+.25))
 mark=~guard&(g['zone']==206)&(abs(x)<width)&(y>top+1.)&(y<top+1.25)
 require(0<mark.sum()<9000 and not g['A'][mark].any() and not g['B'][mark].any(),'invalid pure-liquid mark')
 return mark
def prepare():
 L.provenance();q=P/'base/seeded';g=read(q);start=now();mark=plan(g);marktime=now()-start
 b=R/f'marked{n}'
 for src,dst in zip(pair(q),pair(b)):
  require(not dst.exists(),'existing probe input');shutil.copyfile(src,dst)
 with h5py.File(pair(b)[1],'r+') as f:
  fields=f['results/1/phase-1/cells/SV_UDM_I']
  for key in list(fields):
   blk=fields[key]
   require(not np.any(blk[:,19]),'UDM19 reserved')
   if mark[span(blk)].any():
    arr=blk[:];arr[:,19]=mark[span(blk)]
    attrs=dict(blk.attrs);del blk;del fields[key]
    clone=fields.create_dataset(key,data=arr,compression='gzip',compression_opts=1,chunks=(4096,72))
    for k,val in attrs.items():clone.attrs[k]=val
    del arr,clone
 check=compare(g,read(b));require(check['pass_state'],'staged state differs')
 out=dict(marked=int(mark.sum()),nc=nc,expected=int(nc+3*mark.sum()),plan_s=marktime,uid=[L.sha(f) for f in pair(b)],audit=check)
 L.emit(V/f'plan{n}.json',out);print(out,flush=True)
def select(obj,opt):
 names=[x for x in obj.allowed_values() if x.lower().replace(' ','-').replace('_','-')==opt]
 require(bool(names),'missing setting '+opt);obj.set_state(names[0])
def setup(s):
 A=s.settings;ad=A.mesh.adapt
 select(ad.set.adaption_method,'hanging-node')
 ad.set.maximum_refinement_level.set_state(2);ad.geometry.reconstruct_geometry.set_state(False)
 regs=A.solution.cell_registers
 for tag,idx in [('b12_mark',1),('b12_zero',3)]:
  if tag not in regs.get_object_names():regs.create(name=tag)
  reg=regs[tag];select(reg.type.option,'field-value');f=reg.type.field_value
  select(f.field,'udm-19');select(f.derivative.option,'none');select(f.scaling.option,'none');select(f.option.option,'in-range')
  f.option.in_range.value1.set_state(idx-.49);f.option.in_range.value2.set_state(idx+.49)
 return ad
def change(s,ss,ad,refine,count):
 a,b=('b12_mark','b12_zero') if refine else ('b12_zero','b12_mark')
 ad.manual_refinement_criteria.set_state(a)
 ad.manual_coarsening_criteria.set_state(b)
 tr=ss/'native.trn';off=tr.stat().st_size;ad.list_adaption_cells()
 for _ in range(100):
  with tr.open('rb') as h:h.seek(off);txt=h.read().decode(errors='ignore')
  if re.search(r'marked for both\s*:\s*\d+',txt):break
  time.sleep(.03)
 for key,num in [('refinement',count if refine else 0),('coarsening',0 if refine else 4*count),('both',0)]:
  got=re.findall('marked for '+key+r'\s*:\s*(\d+)',txt)
  require(len(got)==1 and int(got[0])==num,'AMR selection mismatch '+str((key,num,got))+' '+txt[-500:])
 L.demand(s,'dp_before_adapt');ts=now();ad.adapt_mesh();return now()-ts
def go(tag):
 d=R/f'{tag}{n}';metadata=L.read(V/f'plan{n}.json');q=R/f'marked{n}'
 require(not d.exists() and [L.sha(f) for f in pair(q)]==metadata['uid'],'new run and checked input required')
 g=read(q);L.provenance();t0=now();s,t,i=L.session(d,q,1.5625e-8,2,False)
 try:
  begin=now();info=dict(prepare_s=begin-t0,step=i,time=t,nodes=2,plan=metadata)
  def record():
   L.emit(d/'amr.json',info)
  record();ad=setup(s);info['criteria_s']=now()-begin
  for phase in ('refined','restored'):
   target=d/phase;start=now();item=info[phase]={};record()
   item['native_s']=change(s,d,ad,phase=='refined',metadata['marked']);record()
   require(L.stamp(s)==(t,i),'clock changed on adaptation')
   ts=now();s.settings.file.write_case_data(file_name=pair(target)[0].as_posix())
   item['save_s']=now()-ts;record()
   ts=now();new=read(target);item['audit']=compare(g,new);item['audit_s']=now()-ts;record()
   print(phase,item,flush=True)
   require(item['audit']['pass_state'],'state mismatch')
   require(item['audit']['changed']==(metadata['marked'] if phase=='refined' else 0),'unexpected changed count')
   del new;ts=now();L.demand(s,'tana_dp2_resume');L.demand(s,'tana_dp2_step_trace_on')
   require(L.stamp(s)==(t,i),'clock mismatch')
   item['rebind_s']=now()-ts;item['elapsed_s']=now()-start;record()
  info['switching_s']=now()-begin;record();print('AMR OK',info['switching_s'],flush=True)
 finally:
  try:s.settings.file.stop_transcript()
  finally:s.exit(timeout=20,timeout_force=True,wait=12)
if __name__=='__main__':
 if sys.argv[2]=='prepare':prepare()
 else:go(sys.argv[2])
