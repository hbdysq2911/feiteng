"""Offline comparison of conservative face assembly and pressure PCG on a fixed CV4 checkpoint."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import sys, math, json, hashlib, argparse, platform, time
import psutil
from time import perf_counter as now
proc=psutil.Process()
if os.name=='nt': proc.nice(psutil.IDLE_PRIORITY_CLASS)
else: proc.nice(19)
if hasattr(proc,'cpu_affinity'): proc.cpu_affinity([max(proc.cpu_affinity())])
import numpy as np
import scipy as sc
import scipy.sparse as sp
import scipy.sparse.linalg as sla
import numba as nb
import h5py

def check(test,msg):
    if not test: raise RuntimeError(msg)
def digest(f):
    with Path(f).open('rb') as inp: return hashlib.file_digest(inp,'sha256').hexdigest()
def span(b): return slice(int(b.attrs['minId'][0])-1,int(b.attrs['maxId'][0]))
def zones(z):
    return {int(k):slice(int(i)-1,int(j)) for k,i,j in zip(z['id'][:],z['minId'][:],z['maxId'][:])}
def read(g,n,nd=1,dtype=np.float64,fill=np.nan):
    a=np.full(n if nd==1 else (n,nd),fill,dtype)
    for ds in g.values(): a[span(ds)]=ds[:]
    return a
def face_geom(cc,xyz,ids,fidx,l,r):
    t=xyz[ids[fidx]]
    face=t.mean(1)
    av=.5*np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0])
    area=np.linalg.norm(av,axis=1)
    dl=np.einsum('ij,ij->i',av,face-cc[l])
    dr=np.einsum('ij,ij->i',av,cc[r]-face)
    check((area>0).all() and (dl!=0).all() and np.all((dl*dr)[l!=r]>0),'degenerate/inverted')
    return np.abs(dl)/area**2,np.abs(dr)/area**2

def load(manifest):
    run=manifest.parent.parent
    metadata=json.loads(manifest.read_bytes())
    k=metadata['step']
    stats=json.loads((run/'stats'/f'{k:08d}.json').read_bytes())
    base=run/metadata['base']
    case=base.with_suffix('.cas.h5'); data=base.with_suffix('.dat.h5')
    check(digest(case)==metadata['hash']['case'] and digest(data)==metadata['hash']['data'],'pair checksum')
    check(k==stats['step'] and abs(metadata['time_s']-stats['time_s'])<1e-12,'clock')
    with h5py.File(case) as f:
        mesh=f['meshes/1']; cells=mesh['cells']; faces=mesh['faces']
        cz=zones(cells['zoneTopology']); fz=zones(faces['zoneTopology'])
        n=max(a.stop for a in cz.values()); nf=max(a.stop for a in fz.values()); solid=cz[125].stop
        check('tree' not in cells and n==341071 and solid==155565 and cz[125].start==0 and set(cz)=={125,179,152,206},'CV4 mesh')
        names=faces['zoneTopology/name'][0].decode().split(';')
        check(dict(zip(faces['zoneTopology/id'][:],names))[40]=='outlet','outlet')
        xyz=read(mesh['nodes/coords'],int(max(mesh['nodes/zoneTopology/maxId'][:])),3)
        ids=np.full((nf,3),-1,np.int32)
        for b in faces['nodes'].values():
            check((b['nnodes'][:]==3).all(),'non-triangular face')
            ids[span(b)]=b['nodes'][:].reshape(-1,3)-1
        c0=read(faces['c0'],nf,dtype=np.int32,fill=0)-1
        c1=read(faces['c1'],nf,dtype=np.int32,fill=0)-1
    check(c0.min()>=0 and ids.min()>=0,'incomplete topology')
    m=c1>=0
    owners=np.r_[c0,c1[m]]
    check((np.bincount(owners,minlength=n)==4).all(),'non-tet')
    nodes=np.vstack([ids,ids[m]])[owners.argsort()].reshape(-1,12)
    nodes.sort(axis=1)
    tetv=nodes[:,::3]
    check((np.repeat(tetv,3,axis=1)==nodes).all(),'node ownership')
    tet=xyz[tetv]
    vol=np.abs(np.linalg.det(tet[:,1:]-tet[:,:1]))/6
    check((vol>0).all() and abs(vol.sum()-2.4e-6)<1e-13,'volume')
    cc=tet.mean(1)
    del tet,tetv,nodes,owners
    j=np.flatnonzero((c0>=solid)&(c1>=solid)); outlet=np.arange(fz[40].start,fz[40].stop)
    check(np.all(c1[outlet]<0) and np.all(c0[outlet]>=solid),'outlet topology')
    il=c0[j]; ir=c1[j]; ib=c0[outlet]
    dl,dr=face_geom(cc,xyz,ids,j,il,ir)
    db,_=face_geom(cc,xyz,ids,outlet,ib,ib)
    del cc,ids,xyz
    flow=slice(solid,n)
    with h5py.File(data) as f:
        ph=f['results/1/phase-1/cells']
        rho=read(ph['SV_DENSITY'],n)[flow].copy()
        p=read(ph['SV_P'],n)[flow].copy()
        T=read(ph['SV_T'],n)[flow].copy()
        a=read(f['results/1/phase-3/cells/SV_VOF'],n)[flow].copy()
        check(np.all(np.isfinite([rho,p,T,a])) and np.all(rho>0),'invalid fields')
        udm=np.full((n,8),np.nan)
        for ds in ph['SV_UDM_I'].values():
            if span(ds).start>=solid: udm[span(ds)]=ds[:,[26,27,29,40,42,64,65,66]]
        mac,applied,film,clock,ts,geom,active,Ti=udm[flow].T
        check(np.max(abs(clock-metadata['time_s']))<1e-12,'udm clock')
    V=vol[flow]
    check(abs(a@V-stats['vapor_m3'])<1e-20,'phase volume')
    ac=0.0345; tsat=373.12429580541163; L=2256400.; R=461.5228083
    tau=1-tsat/647.096
    rhov=322.*math.exp(sum(b*tau**j for b,j in zip([-2.03150240,-2.68302940,-5.38626492,-17.2991605,-44.7586581,-63.9201063],[1/3,2/3,4/3,3,37/6,71/6])))
    K=2*ac/(2-ac)*rhov*L/math.sqrt(2*math.pi*R*tsat**3)
    mask=active>0
    check(np.all(ts==tsat) and np.all(mac==applied) and np.all(film==0),'different closure/active film')
    S=K*(Ti-tsat)*active
    err=np.linalg.norm(S-mac)/np.linalg.norm(mac)
    check(err<1e-10,'Tanasawa mismatch')
    source=dict(cells=int(mask.sum()),K_kg_m2_s_K=K,active_area_m2=float(active@V),recomputed_evap=float(np.maximum(S,0)@V),
                logged_evap=stats['evap'],pointwise_max_abs_error_kg_m3_s=float(np.max(abs(mac-S))),relative_l2=float(err),
                max_abs_Taccepted_vs_Tsource_K=float(np.max(abs(T[mask]-Ti[mask]))),
                accepted_T_source_rel_L2=float(np.linalg.norm(K*(T-tsat)*active-mac)/np.linalg.norm(mac)))
    grid=dict(cells=n,flow=n-solid,fluid_internal_faces=len(il),outlet_faces=len(ib),min_rho=float(rho.min()),max_rho=float(rho.max()),pressure_range_Pa=[float(p.min()),float(p.max())],volume_m3=float(vol.sum()),vapor_m3=float(a@V))
    return metadata,grid,source,(il-solid,ir-solid,ib-solid,dl,dr,db),rho,p

def assemble_ref(mesh,rho):
    i,j,out,dl,dr,db=mesh
    k=1./(dl*rho[i]+dr*rho[j]); h=1./(db*rho[out]); n=len(rho)
    diag=np.bincount(i,k,n)+np.bincount(j,k,n)+np.bincount(out,h,n)
    ids=np.arange(n,dtype=np.int32)
    return sp.coo_matrix((np.r_[diag,-k,-k],(np.r_[ids,i,j],np.r_[ids,j,i])),shape=(n,n)).tocsr()

def prepare(mesh,n):
    i,j,out,*_=mesh
    ids=np.arange(n,dtype=np.int32)
    offsets=np.arange(n+2*len(i),dtype=np.int32)
    csr=sp.coo_matrix((offsets,(np.r_[ids,i,j],np.r_[ids,j,i])),shape=(n,n)).tocsr()
    check(csr.nnz==len(offsets),'duplicate neighbor pair')
    rev=np.empty_like(offsets); rev[csr.data]=offsets
    return rev,csr.indices,csr.indptr

@nb.njit(fastmath=False,cache=False)
def scatter(i,j,out,dl,dr,db,rho,rev):
    n=len(rho); nface=len(i)
    d=np.zeros(n,np.float64)
    d1=np.zeros(n,np.float64)
    dw=np.zeros(n,np.float64)
    val=np.empty_like(rev,dtype=np.float64)
    for f in range(nface):
        l=i[f]; r=j[f]; k=1./(dl[f]*rho[l]+dr[f]*rho[r])
        val[rev[n+f]]=-k; val[rev[n+nface+f]]=-k
        d[l]+=k; d1[r]+=k
    for f in range(len(out)):
        l=out[f]; dw[l]+=1./(db[f]*rho[l])
    for m in range(n):
        val[rev[m]]=d[m]+d1[m]+dw[m]
    return val

def assemble(mesh,rho,plan):
    rev,ix,ptr=plan
    return sp.csr_matrix((scatter(*mesh,rho,rev),ix,ptr),shape=(len(rho),len(rho)))

@nb.njit(fastmath=False,cache=False)
def aggregates(ptr,ix,data):
    n=len(ptr)-1; ans=np.full(n,-1,np.int32); ng=0
    # Greedy aggregations on strong negative couplings. Only smoother/preconditioner.
    for i in range(n):
        if ans[i]>=0: continue
        strongest=0.
        for k in range(ptr[i],ptr[i+1]):
            if data[k]<0: strongest=max(strongest,-data[k])
        if strongest==0: continue
        begin=ng
        for k in range(ptr[i],ptr[i+1]):
            j=ix[k]
            if -data[k]>.08*strongest and ans[j]<0:
                ans[j]=begin; ans[i]=begin
        if ans[i]>=0: ng+=1
    for i in range(n):
        if ans[i]>=0: continue
        best=-1; strongest=0.
        for k in range(ptr[i],ptr[i+1]):
            j=ix[k]
            if ans[j]>=0 and -data[k]>strongest:
                strongest=-data[k]; best=ans[j]
        if best<0: best=ng; ng+=1
        ans[i]=best
    return ans,ng

def precondition(A):
    levels=[]
    while A.shape[0]>450:
        n=A.shape[0]
        agg,ng=aggregates(A.indptr,A.indices,A.data)
        check(ng<n,'coarsening stagnation')
        P=sp.csr_matrix((np.ones(n),agg,np.arange(n+1,dtype=np.int32)),shape=(n,ng))
        dinv=1./A.diagonal()
        w=4./(3.*np.max((abs(A)@np.ones(n))*dinv))
        D=dinv*w
        if len(levels)<2:
            P=(P-sp.diags(D)@(A@P)).tocsr()
        R=P.T.tocsr()
        levels.append((A,D,P,R))
        A=(R@(A@P)).tocsr()
        A=((A+A.T)*.5).tocsr()
    coarse=sla.splu(A.tocsc())
    def step(level,b):
        if level==len(levels): return coarse.solve(b)
        K,D,P,R=levels[level]
        x=D*b
        r=b-K@x
        x+=P@step(level+1,R@r)
        x+=D*(b-K@x)
        return x
    sizes=[[l[0].shape[0],l[0].nnz] for l in levels]+[[A.shape[0],A.nnz]]
    return sla.LinearOperator(levels[0][0].shape,matvec=lambda b: step(0,b),dtype=np.float64),sizes

@nb.njit(fastmath=False,cache=False)
def face_product(Adata,irev,il,ir,ib,ko,x):
    # Sum pairwise conservative face differences without subtracting large row totals.
    n=len(x)
    y=np.zeros(n,np.float64)
    for f in range(len(il)):
        i=il[f]; j=ir[f]
        q=-Adata[irev[n+f]]*(x[i]-x[j])
        y[i]+=q; y[j]-=q
    for f in range(len(ib)):
        y[ib[f]]+=ko[f]*x[ib[f]]
    return y

def solve(A,b,reference,M,rtol):
    start=now(); count=0
    def cb(x):
        nonlocal count
        count+=1
    x,flag=sla.cg(A,b,M=M,rtol=rtol,atol=0.,maxiter=3500,callback=cb)
    # Check direct residual rather than relying on the recurrent CG norm.
    r0=float(np.linalg.norm(b-A@x)/np.linalg.norm(b))
    n0=count
    restarts=0
    while flag==0 and restarts<2:
        residual=b-A@x
        rel=float(np.linalg.norm(residual)/np.linalg.norm(b))
        if rel<=rtol: break
        delta,flag=sla.cg(A,residual,M=M,rtol=.2*rtol/rel,atol=0.,maxiter=3500,callback=cb)
        x+=delta
        restarts+=1
    elapsed=now()-start
    result=dict(solve_s=elapsed,iterations=count,status=flag,first_residual=r0,initial_iterations=n0,restarts=restarts,
                residual=float(np.linalg.norm(A@x-b)/np.linalg.norm(b)),
                rel_L2_P=float(np.linalg.norm(x-reference)/np.linalg.norm(reference)),
                max_abs_Pa=float(np.max(abs(x-reference))))
    print(result,flush=True)
    return result

def test(manifest,output,reps,rtol):
    start=now()
    meta,grid,src,m,rho,p=load(manifest)
    result=dict(pair=meta,grid=grid,sources=src,load_s=now()-start,rtol=rtol,threads=1,cpu=proc.cpu_affinity(),
                script_sha256=digest(__file__),software=[sys.version,platform.processor(),np.__version__,sc.__version__,h5py.__version__,nb.__version__])
    print('fields',src,flush=True)
    then=now(); plan=prepare(m,len(p)); result['prepare_s']=now()-then
    then=now(); A=assemble(m,rho,plan)
    aggregates(A.indptr,A.indices,A.data)
    result['jit_plus_warmup_s']=now()-then
    R=assemble_ref(m,rho); err=A-R
    check(err.nnz==0,'cached matrix differs')
    check((A-A.T).nnz==0,'matrix not symmetric')
    result['nnz']=A.nnz
    result['matrix_diff_nnz']=err.nnz
    result['assembly']=[]
    for it in range(7):
        t={}
        for key in (['cache','ref'] if it%2 else ['ref','cache']):
            then=now()
            if key=='cache': A=assemble(m,rho,plan)
            else: R=assemble_ref(m,rho)
            t[key]=now()-then
        result['assembly'].append(t)
    print('assembly',result['assembly'],flush=True)
    il,ir,ib,dl,dr,db=m
    ko=1./(db*rho[ib])
    def product(x):
        return face_product(A.data,plan[0],il,ir,ib,ko,x)
    L=sla.LinearOperator(A.shape,matvec=product,dtype=np.float64)
    then=now()
    b=L@p
    result["jit_flux_plus_warmup_s"]=now()-then
    result["CSR_to_flux_relative_roundoff"]=float(np.linalg.norm(R@p-b)/np.linalg.norm(b))
    then=now(); M,sizes=precondition(A)
    result['setup_amg_s']=now()-then
    result['sizes']=sizes
    print('AMG levels',sizes,'setup',result['setup_amg_s'],flush=True)
    then=now(); inv=1./A.diagonal()
    J=sla.LinearOperator(A.shape,matvec=lambda x: inv*x,dtype=np.float64)
    result['setup_diag_s']=now()-then
    result['runs']=[]
    for it in range(reps):
        rec={}
        for key in (['diag','amg'] if it%2 else ['amg','diag']):
            print('solver',key,it,flush=True)
            rec[key]=solve(L,b,p,M if key=='amg' else J,rtol)
        result['runs'].append(rec)
        result['peak_rss_MB']=getattr(proc.memory_info(),'peak_wset',0)/1.e6
        output.write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf8')
    check(all(s['status']==0 and s['residual']<=rtol for row in result['runs'] for s in row.values()),'failed residual')

if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('manifest',type=Path)
    arg.add_argument('output',type=Path)
    arg.add_argument('--repeat',type=int,default=3)
    arg.add_argument('--rtol',type=float,default=1.e-11)
    a=arg.parse_args()
    check(a.repeat>=1 and 0<a.rtol<1.,'arguments')
    test(a.manifest,a.output,a.repeat,a.rtol)


