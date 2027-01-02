"""Pressure operator on all active fluid triangles. Processor boundaries are already assembled in the saved CFF.
This is an independent operator experiment. No pressure or phase field is written back."""
import os,sys,time,json,hashlib
from pathlib import Path
for var in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):os.environ[var]='1'
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here),str(here/'mg')]
import h5py,numpy as np
from scipy.sparse.linalg import cg
from vcycle import Hierarchy
from change import assemble
now=time.perf_counter

def build(q,g,dt,rate):
 from leaf2 import topo,span,unpack,pair
 cas,dat=pair(q);n0=g['N'];fluid=g['zone']!=125;N=int(fluid.sum())
 X=g['X'][fluid];V=g['V'][fluid];sel=g['active'][fluid]
 mapping=np.full(n0,-1,'i4');mapping[sel]=np.arange(N)
 with h5py.File(cas) as f:
  m=f['meshes/1'];faces=m['faces'];z=topo(faces['zoneTopology']);nf=max(v.stop for v in z.values())
  xyz=unpack(m['nodes/coords'],int(max(m['nodes/zoneTopology/maxId'][:])))
  ids=np.full((nf,2),-1,'i4')
  for b in faces['nodes'].values():ids[span(b)]=b['nodes'][:].reshape(-1,2)-1
  c0=unpack(faces['c0'],nf,0).astype('i4')-1;c1=unpack(faces['c1'],nf,0).astype('i4')-1
  i=np.where(c0>=0,mapping[c0],-1);j=np.where(c1>=0,mapping[c1],-1)
  use=(i>=0)&((c1<0)|(j>=0))&(ids[:,0]>=0)
  for k,t in zip(faces['zoneTopology/id'][:],faces['zoneTopology/zoneType'][:]):
   if t==31:use[z[k]]=False
  inner=use&(j>=0);out=np.zeros(nf,bool);out[z[40]]=True;out&=use
  wall=use&~inner&~out;assert out.any()
  a,b=xyz[ids[:,0]],xyz[ids[:,1]]
  mid=.5*(a+b);e=b-a;L=np.linalg.norm(e,axis=1)
  assert (L[use]>0).all()
  l,r=i[inner],j[inner]
  count=np.bincount(i[use],minlength=N)+np.bincount(r,minlength=N)
  assert count.min()>=3 and count.max()<=6
  def dist(idx,c):
   v=mid[idx]-X[c[idx]];d=e[idx]
   return abs(v[:,0]*d[:,1]-v[:,1]*d[:,0])/L[idx]
  area=.5*(np.bincount(i[use],dist(use,i)*L[use],minlength=N)+np.bincount(r,dist(inner,j)*L[inner],minlength=N))
  np.testing.assert_allclose(area,V,rtol=1e-8,atol=1e-20)
  geo=(N,l,r,L[inner],dist(inner,i),dist(inner,j),i[out],L[out]/dist(out,i))
 with h5py.File(dat) as f:
  d=f['results/1']
  def cells(k):return unpack(d[k],n0)[sel]
  al=g['A'][fluid];rl=cells('phase-2/cells/SV_DENSITY');rv=cells('phase-3/cells/SV_DENSITY')
  assert np.all(rl>0) and np.all(rv>0)
  qf=unpack(d['phase-1/faces/SV_VFLUX'],nf)
  sm=cells('phase-1/cells/SV_MASS_TRANSFER')
  assert np.isfinite(qf[inner|out]).all() and np.isfinite(sm).all()
  assert np.max(np.abs(np.nan_to_num(qf[wall])))==0.
  net=np.bincount(i[inner|out],qf[inner|out],minlength=N)-np.bincount(j[inner],qf[inner],minlength=N)
  np.testing.assert_allclose(net.sum(),qf[out].sum(),atol=np.sum(abs(qf[use&~wall]))*1e-11,rtol=0.)
  np.testing.assert_allclose(V@sm,rate,rtol=2e-8,atol=1e-15)
  defect=V*sm*(1./rv-1./rl)-net
 A=assemble(geo,al,rl,rv)
 return A,defect/dt,dict(n=N,entries=A.nnz,max_sides=int(count.max()),defect_l2_m2_s=float(np.linalg.norm(defect)),
                          source_kg_m_s=float(V@sm),outlet_m2_s=float(qf[out].sum()))
def product(A,x):
    """Return a high and a low contribution to each row, in binary64."""
    a=A.indptr
    width=int(np.diff(a).max())
    if width>7:raise ValueError('expected at most six active faces')
    high=np.zeros_like(x);low=np.zeros_like(x)
    for k in range(width):
        off=a[:-1]+k
        good=off<a[1:]
        jj=np.where(good,off,0)
        left=np.where(good,A.data[jj],0.)
        right=x[A.indices[jj]]
        mul=left*right
        # Dekker splitting, with 27-bit split. Inputs are normal CFD values.
        v=134217729.*left;lh=v-(v-left);ll=left-lh
        v=134217729.*right;rh=v-(v-right);rl=right-rh
        err=((lh*rh-mul)+lh*rl+ll*rh)+ll*rl
        s=high+mul;d=s-high
        low+=err+((high-(s-d))+(mul-d))
        high=s
    return high,low

def project(A,b,M,view=None):
    scale=np.linalg.norm(b)
    assert scale>0
    marks=[];count=0
    if view:view.observe(0,1.0,"主求解")
    def add(x):
        nonlocal count
        count+=1
        if view and count%6==0:
            rhs=r if marks else b
            view.observe(count,np.linalg.norm(rhs-A@x)/scale,'缺陷修正' if marks else '主求解')
    x,flag=cg(A,b,M=M,rtol=1.e-10,atol=0.,maxiter=880,callback=add)
    if flag:raise ArithmeticError('initial PCG failed')
    marks.append(count)
    h,l=product(A,x)
    r=(b-h)-l
    y,flag=cg(A,r,M=M,rtol=0.,atol=2.e-15*scale,maxiter=900-count,callback=add)
    if flag:raise ArithmeticError('correction PCG failed')
    marks.append(count)
    # Error-free TwoSum. Retain the low part for subsequent projection.
    hi=x+y
    z=hi-x
    lo=(x-(hi-z))+(y-z)
    q,t=product(A,hi)
    u,v=product(A,lo)
    r=(((b-q)-t)-u)-v
    err=float(np.linalg.norm(r)/scale)
    fp64=float(np.linalg.norm(b-A@hi)/scale)
    if view:view.observe(count,err,"终值")
    return (hi,lo),dict(iterations=count,milestones=marks,residual_two_parts=err,
                  residual_rounded=fp64,success=err<=2.e-10,passes_rounded=fp64<=2.e-10,
                  max_hi_Pa=float(np.max(abs(hi))),max_lo_Pa=float(np.max(abs(lo))))


def test(A,b,dt,view=None):
 t=now();cpu=time.process_time();V=Hierarchy(A);op=V.asop();a=now()
 (x,lo),d=project(A,b,op,view)
 stop=now()
 return dict(setup_s=a-t,solve_s=stop-a,elapsed_s=stop-t,cpu_s=time.process_time()-cpu,
             sizes=V.describe()['sizes'],**d,defect_m2_s=dt*float(np.linalg.norm(b))*d['residual_two_parts'])
def main():
 n=int(sys.argv[1]);tag=sys.argv[2];base=here.parent/'stage12'/('I2' if n==2 else 'D3')
 sys.path[:0]=[str(base),str(here.parent/'stage12/amr')]
 from model import s,r,w,get,v
 import leaf2 as leaf
 import engine as L
 spec=get((base if tag in ('ref','legacy') else s/f'Path{n}')/'planar.json');leaf.nc=spec['cells'];leaf.signature=spec['signature']
 stem=r/f'{tag}{n}';p=stem/'step104'
 if tag=='legacy':
  import csv
  stem=w/'runs/stage12'/('primed2' if n==2 else 'both3')
  p=stem/'checkpoints/step00000104'
  rec=list(csv.DictReader((stem/'monitor.csv').read_text('utf-8-sig').splitlines()))[-1]
  info={k:float(rec[k]) for k in ['step','dt_s','evap','cond','film']}
 else:info=get(stem/'result.json')['steps'][-1]
 assert info['step']==104 and info['film']==0
 dt=info['dt_s'];rate=info['evap']-info['cond']
 t=now();g=leaf.read(p,True);a=now();A,b,stats=build(p,g,dt,rate);stats.update(read_s=a-t,assembly_s=now()-a)
 del g
 stats['sha256']=[L.sha(f) for f in leaf.pair(p)]
 stats['dt_s']=dt;stats['tests']=[]
 view=None;prefix='leaf'
 if '--watch' in sys.argv:
  from residual_view import Graph
  view=Graph(f'{n} mm · {tag} · 第 104 步 · {len(b):,} 个流体单元');prefix='watch'
 for k in range(int(sys.argv[3])):
  row=test(A,b,dt,view);stats['tests'].append(row);L.emit(v/f'{prefix}_{tag}{n}.json',stats)
  print(tag,n,stats['n'],row,flush=True)
 if view:view.hold()
if __name__=='__main__':main()
