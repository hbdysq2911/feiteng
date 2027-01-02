"""Moving geometry and short-window CFF replay, no CFD time integration."""
from pathlib import Path
import argparse, json, sys, os, time, ctypes
for name in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'

def headroom():
    if os.name!='nt':return
    start=time.perf_counter()
    while True:
        a=(ctypes.c_ulonglong*8)();a[0]=64
        if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(a)):raise OSError('memory status')
        if a[4]>=2.0e9:return
        if time.perf_counter()-start>900:raise TimeoutError('available commit below 2 GB')
        time.sleep(3)
if os.name=='nt':
    kr=ctypes.windll.kernel32
    if not kr.SetPriorityClass(ctypes.c_void_p(-1),0x4000):raise OSError('priority')
headroom()
import h5py
import numpy as np

def make_cases(pitch):
    labels=['separated','approach','gap','neck','joined','rise','drift','upper']
    circ=[]
    for y,half,r in [(1.05,pitch/2,.71),(1.48,.99,.77),(1.84,.845,.795),(2.20,.73,.813)]:
        circ.append([(-half,y,r),(half,y,r)])
    for x,y,r in [(.06,2.88,1.14),(.30,4.73,1.14),(1.05,6.62,1.14),(1.48,8.73,1.14)]:
        circ.append([(x,y,r)])
    return labels,circ

def fraction(xy,tri,circles):
    d=np.full(len(xy),np.inf)
    for x,y,r in circles:
        d=np.minimum(d,np.hypot(xy[:,0]-x*.001,xy[:,1]-y*.001)-r*.001)
    lo,mi,hi=np.sort(d[tri],axis=1).T
    a=np.zeros(len(tri));a[hi<=0]=1
    j=(lo<0)&(mi>=0)&(hi>0)
    a[j]=lo[j]**2/((mi[j]-lo[j])*(hi[j]-lo[j]))
    j=(mi<0)&(hi>0)
    a[j]=1-hi[j]**2/((hi[j]-lo[j])*(hi[j]-mi[j]))
    assert np.isfinite(a).all() and a.min()>=0 and a.max()<=1
    return a

def load(prefix,parents,farpath):
    sys.path.insert(0,str(farpath.resolve()))
    import far as f
    cas=Path(str(prefix)+'.cas.h5');dat=Path(str(prefix)+'.dat.h5')
    info=json.loads((parents/'check.json').read_bytes())
    assert info['step']==104 and (info['cas'],info['dat'])==(f.digest(cas),f.digest(dat))
    with h5py.File(cas) as c,h5py.File(dat) as d:
        n,pool,tri,xy,V,x,y,radii,bnd,lower,links,fc,nf=f.geometry(c)
        start=f.zones(c['meshes/1/cells'])[125].stop
        ref=f.read(d['results/1/phase-3/cells/SV_VOF'],n)[start:]
        assert len(ref)==n-start and 0<=ref.min()<=ref.max()<=1
    with np.load(parents/'parents.npz') as p:
        assert np.array_equal(p['area'],V) and p['pool_start']==pool.start
    return info,tri,xy,ref,V,pool.start-start

def main():
    args=argparse.ArgumentParser()
    for a in ('prefix','parent_dir','far_path','out'):args.add_argument(a,type=Path)
    q=args.parse_args()
    q.out.mkdir(parents=True,exist_ok=True)
    info,tri,xy,ref,V,nbase=load(q.prefix,q.parent_dir,q.far_path)
    labels,circles=make_cases(info['pitch'])
    A=np.broadcast_to(ref,(len(labels),len(ref))).copy()
    assert (ref[nbase:]==0).all()
    for j,c in enumerate(circles):
        A[j,nbase:]=fraction(xy,tri,c)
    note=dict(labels=labels,circles_mm=circles,base_fluid_cells=nbase,cas_sha=info['cas'],dat_sha=info['dat'],
              pitch_mm=info['pitch'],geometric_area_m2=(A[:,nbase:]@V).tolist(),
              source='Manufactured geometry, not a time integration. Actual pit fractions retained.')
    (q.out/'frames.json').write_text(json.dumps(note,indent=2),encoding='utf8')
    tmp=q.out/'partial.npz'
    np.savez_compressed(tmp,alpha=A,labels=labels,cas_sha=info['cas'],dat_sha=info['dat'])
    tmp.rename(q.out/'frames.npz')
    print('ready',info['pitch'],A.shape,flush=True)
if __name__=='__main__':main()
