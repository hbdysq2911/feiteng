"""Replay single-host CV4 reconstruction on a matched stage8 checkpoint, no Fluent."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import argparse, ctypes as ct, hashlib, json, subprocess
from pathlib import Path
from time import perf_counter
import psutil
proc=psutil.Process()
proc.nice(psutil.IDLE_PRIORITY_CLASS)
proc.cpu_affinity([max(proc.cpu_affinity())])
import h5py, numpy as np

def check(test, label):
    if not test: raise RuntimeError(label)

def digest(file):
    with file.open('rb') as fp:
        return hashlib.file_digest(fp,'sha256').hexdigest()

def sliceid(ds):
    return slice(int(ds.attrs['minId'][0])-1,int(ds.attrs['maxId'][0]))

def between(s,begin,end):
    i=s.index(begin)
    return s[i:s.index(end,i)]

def build(src,builddir):
    builddir=builddir.resolve()
    builddir.mkdir(exist_ok=True,parents=True)
    clang=Path(os.environ['AWP_ROOT251'])/'fluent/ntbin/clang/bin'
    driver=Path(__file__).resolve().with_name('area_driver.c')
    files=[src/s for s in ('simplex.h','pit_lvira.h','cuts.h','model.c')]
    sm,lv,cut,model=[f.read_text(encoding='utf8') for f in files]
    geo=between(model,'static int pm_geo_finite(', 'static double pm_geo_dot3(')
    geo+=between(model,'static int pm_geo_solve_sym(', 'static int pm_geo_wls_init(')
    cut=between(cut,'static int cv_ls_direction(', '#endif')
    # Freeze read-only graph inputs. Replace mutable file-scope counters with
    # per-cell values, without changing the arithmetic or stencil search.
    cut=cut.replace('static double cut_area(PMCell *p){',
        '''static double cut_area(const PMCell *p,const PMCell *pm_cells,const int *pm_neighbors,int *diag){
         int cv_calls=0, cv_fallback=0, cv_unchanged=0, cv_seed_fail=0, cv_wide_fail=0;''')
    cut=cut.replace('return b7_interface(',
        '''diag[0]=inner;diag[1]=count;diag[2]=cv_seed_fail;diag[3]=cv_wide_fail;diag[4]=cv_fallback;
         return b7_interface(''')
    check('diag[4]' in cut and 'const int *pm_neighbors' in cut,'source mismatch')
    header=builddir/'cv4_actual.h'
    h=geo+sm.replace('#include <math.h>','')+lv.replace('#include "simplex.h"','')+cut
    header.write_text(h,encoding='utf8')
    opt=['/nologo','/c','/O2','/fp:precise','/clang:-ffp-contract=off','/GS-',
         '/Gs9999999','/Zl','/clang:-fno-math-errno','/I.']
    kw=dict(cwd=builddir,check=True,env=dict(os.environ,TEMP=str(builddir),TMP=str(builddir)),
            creationflags=subprocess.IDLE_PRIORITY_CLASS|subprocess.CREATE_NO_WINDOW)
    for cmd in ([clang/'clang-cl.exe',*opt,driver],
                [clang/'lld-link.exe','/threads:no','/dll','/noentry','/nodefaultlib',
                 'area_driver.obj','/out:area_driver.dll']):
        try:
            subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,**kw)
        except subprocess.CalledProcessError as failure:
            raise RuntimeError(failure.output.decode(errors='replace')) from failure
    lib=ct.CDLL(str(builddir/'area_driver.dll'))
    I,D,B=[np.ctypeslib.ndpointer(t,flags='C_CONTIGUOUS') for t in (np.int32,np.float64,np.uint8)]
    lib.topology.argtypes=[B,I,I,ct.c_int,ct.c_int,I,I,I,D,D,D,I]
    lib.prepare.argtypes=[ct.c_int,B,I,D,D,I]
    lib.sweep.argtypes=[ct.c_int,I,B,I,D,I]
    lib.sweep.restype=None
    return lib,dict(compilation=opt,hash={f.name:digest(f) for f in
                    [*files,driver,header,Path(__file__),clang/'clang-cl.exe',clang/'lld-link.exe']})

N=185506
FIRST=155565

def topology(lib,mesh,key,grid):
    ff=mesh['faces']
    c0=ff['c0/1'][:].astype(np.int32)-FIRST-1
    c1=np.full(len(c0),-1,np.int32)
    for ds in ff['c1'].values(): c1[sliceid(ds)]=ds[:].astype(np.int32)-FIRST-1
    xyz=mesh['nodes/coords/1'][:]
    ids=ff['nodes/1/nodes'][:].reshape(-1,3).astype(np.int32)-1
    check(xyz.shape[1]==3 and xyz.ndim==2 and np.all(ff['nodes/1/nnodes'][:]==3)
          and len(ids)==len(c0) and ids.min()>=0 and ids.max()<len(xyz),'face vertices')
    with np.load(grid) as f:
        centers=np.ascontiguousarray(f['x_m'][FIRST:])
        vol=np.ascontiguousarray(f['volume'][FIRST:])
        zone=f['zone'][FIRST:]
    check(centers.shape==(N,3) and vol.shape==(N,) and vol.min()>0,'centers')
    # Fluent centroid ordering can differ at roundoff ties. The archived
    # integer key, not a re-sort of reconstructed coordinates, defines order.
    ix=np.argsort(key)
    check(np.array_equal(key[ix],np.arange(1,N+1)) and np.all(np.diff(zone[ix])>=0)
          and np.all((np.diff(centers[ix,0])>=-1.e-14)|(np.diff(zone[ix])>0)), 'UDM20 keys')
    cells=np.empty((N,lib.rowbytes()),np.uint8)
    vi=np.full((N,4),-1,np.int32)
    nb=np.full((N,4),-1,np.int32)
    rc=lib.topology(cells,nb,vi,N,len(c0),c0,c1,ids,xyz,centers,vol,key)
    check(rc==0 and (nb>=0).sum()==2*354226,'topology '+str(rc))
    # Confirm that graph and geometry use the same cell numbering.
    err=0.
    for j in range(0,N,8192):
        sl=slice(j,j+8192)
        err=max(err,float(np.abs(xyz[vi[sl]].mean(axis=1)-centers[sl]).max()))
    check(err<1.e-12,'geometry alignment')
    return cells,nb,vol,err

def replay(lib,cells,nb,vol,a,ref,ga,key,repeat):
    check(a.shape==(N,) and a.min()>=0 and a.max()<=1,'alpha')
    normal=np.zeros(N)
    active=np.empty(N,np.int32)
    n=lib.prepare(N,cells,nb,a,normal,active)
    active=active[:n]
    check(n>0 and np.all(np.diff(active)>0),'active hosts')
    area=np.zeros(N)
    diag=np.zeros((N,5),np.int32)
    t=perf_counter()
    lib.sweep(n,active,cells,nb,area,diag)
    elapsed=perf_counter()-t
    check(np.isfinite(area).all() and np.all(area[active]>0),'bad area')
    mixed=(a>1.e-5)&(a<1.-1.e-5)
    norm=np.linalg.norm
    diff=(area-ref)*vol
    data=dict(active_hosts=n,candidate_hosts=int(mixed.sum()),wall_s=elapsed,
              geom_area_m2=float(area@vol),area_signed_rel_error=float(diff.sum()/(ref@vol)),
              area_L2_rel_error=float(norm(diff)/norm(ref*vol)),
              aov_L2_rel_error=float(norm(area-ref)/norm(ref)),
              max_abs_area_error_m2=float(np.abs(diff).max()),
              max_abs_aov_error_per_m=float(np.abs(area-ref).max()),
              support_xor=int(((area>0)!=(ref>0)).sum()),
              saved_ga_vs_rebuilt_rel_L2=float(norm((ga-normal)[mixed])/norm(ga[mixed])),
              using_saved_ga_support_xor=int(((mixed&(ga>1.))!=(ref>0)).sum()),
              max_neighbor_counts_with_host=diag.max(axis=0)[:2].tolist(),
              fallback_counts=diag.sum(axis=0)[2:].tolist())
    if repeat:
        # Emulate a reordered 8-way schedule sequentially on ONE core.
        order=np.ascontiguousarray(active[np.argsort(key[active])])
        batches=np.array_split(order,8)
        out=np.zeros_like(area)
        flags=np.zeros_like(diag)
        t=perf_counter()
        for block in reversed(batches):
            lib.sweep(len(block),block,cells,nb,out,flags)
        data['reordered_wall_s']=perf_counter()-t
        data['bitwise_8_batches']=bool(np.array_equal(out.view(np.uint64),area.view(np.uint64))
            and np.array_equal(flags,diag))
        check(data['bitwise_8_batches'],'ordering dependent')
    return data,area

def main():
    cli=argparse.ArgumentParser()
    for name in ['checkpoint','source','build']:cli.add_argument(name,type=Path)
    args=cli.parse_args()
    pair=json.loads(args.checkpoint.read_bytes())
    run=args.checkpoint.parent.parent
    stem=run/pair['base']
    case=stem.with_suffix('.cas.h5')
    data=stem.with_suffix('.dat.h5')
    grid=run/'grids/s158_3add3b48.npz'
    check(pair['step']==200 and pair['hash']==dict(case=digest(case),data=digest(data)),'pair')
    lib,result=build(args.source,args.build)
    result.update(pair=pair,grid_sha256=digest(grid),cpu=proc.cpu_affinity(),h5py=h5py.__version__,
                  numpy=np.__version__)
    with h5py.File(data) as f:
        cols=np.full((N,5),np.nan)
        for ds in f['results/1/phase-1/cells/SV_UDM_I'].values():
            sl=sliceid(ds)
            if sl.start<FIRST:continue
            cols[sl.start-FIRST:sl.stop-FIRST]=ds[:,[20,25,40,64,65]]
        check(np.isfinite(cols).all() and np.max(abs(cols[:,2]-pair['time_s']))<1.e-12,'UDM clock')
        check(np.array_equal(cols[:,3],cols[:,4]),'film masking differs; compare UDM64 only')
        key=cols[:,0].astype(np.int32)
        ga=cols[:,1]
        ref=cols[:,4]
        group=f['results/1/phase-3/cells']
        alpha={k:group[k+'/1'][:] for k in ('SV_VOF_M1','SV_VOF')}
    previous=run/'previous.json'
    if previous.exists():
        prev=json.loads(previous.read_bytes())
        old=(run/prev['base']).with_suffix('.dat.h5')
        if prev['step']==199 and old.exists():
            check(digest(old)==prev['hash']['data'],'bad previous data')
            with h5py.File(old) as f:
                a=f['results/1/phase-3/cells/SV_VOF/1'][:]
                check(np.array_equal(a,alpha['SV_VOF_M1']),'M1 mismatch')
            result.update(m1_equals_step199=True,previous_data_sha256=prev['hash']['data'])
    with h5py.File(case) as f:
        cells,nb,vol,err=topology(lib,f['meshes/1'],key,grid)
    result.update(max_centroid_error_m=err,udm64_equals_65=True,reference_area_m2=float(ref@vol),
                  reference_active=int((ref>0).sum()))
    for tag,a in alpha.items():
        rr,area=replay(lib,cells,nb,vol,a,ref,ga,key,tag=='SV_VOF_M1')
        result[tag]=rr
    r=result['SV_VOF_M1']
    check(r['active_hosts']==5550 and r['support_xor']==0 and
          abs(r['area_signed_rel_error'])<1.e-7 and r['area_L2_rel_error']<1.e-6,
          'unexpected step-200 area replay')
    check(result['SV_VOF']['saved_ga_vs_rebuilt_rel_L2']<1.e-9,'gradient time layer')
    result['peak_working_set_bytes']=proc.memory_info().peak_wset
    print(json.dumps(result,indent=2,allow_nan=False))

if __name__=='__main__':main()
