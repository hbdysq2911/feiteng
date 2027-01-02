"""Offline two-level FV cell agglomeration on an existing all-triangle CFF mesh.

Never writes a mesh, solver history or solution file. No Eulerian time advance.
Inputs: <prefix>.cas.h5, <prefix>.dat.h5. Coordinates and properties are SI.
"""
from pathlib import Path
import argparse, time, json, hashlib
import numpy as np
import h5py
HOLD = .0006                 # lower pool strip retained at fine resolution
POOL, COPPER = 206, 125
def digest(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()
def zones(g):
    z = g['zoneTopology']
    return {int(i):slice(int(a)-1,int(b)) for i,a,b in zip(z['id'][:],z['minId'][:],z['maxId'][:])}
def read(g, n, fill=0, column=None, dtype='f8'):
    out = np.full(n,fill,dtype)
    for b in g.values():
        lo,hi = int(b.attrs['minId'][0])-1,int(b.attrs['maxId'][0])
        out[lo:hi] = b[:] if column is None else b[:,column]
    return out
def geometry(h):
    m=h['meshes/1']
    assert 'tree' not in m['cells']
    f=m['faces']
    fc=zones(f)
    cz=zones(m['cells'])
    assert set(cz)=={125,179,152,206}
    nface=max(b.stop for b in fc.values())
    N=max(b.stop for b in cz.values())
    pool=cz[POOL]
    assert pool.stop==N
    n=N-pool.start
    c0=read(f['c0'],nface,dtype='i4')-pool.start-1
    c1=read(f['c1'],nface,dtype='i4')-pool.start-1
    xyz=m['nodes/coords']
    nn=int(max(m['nodes/zoneTopology/maxId'][:]))
    xy=np.empty((nn,2))
    for b in xyz.values():
        xy[int(b.attrs['minId'][0])-1:int(b.attrs['maxId'][0])]=b[:]
    ends=np.empty((nface,2),np.int32)
    for b in f['nodes'].values():
        assert (b['nnodes'][:]==2).all()
        ends[int(b.attrs['minId'][0])-1:int(b.attrs['maxId'][0])]=b['nodes'][:].reshape(-1,2)-1
    adj=np.r_[c0[c0>=0],c1[c1>=0]]
    assert len(adj)==3*n and (np.bincount(adj)==3).all()
    t=np.vstack([ends[c0>=0],ends[c1>=0]])[adj.argsort()].reshape(n,6)
    del adj,ends
    t.sort(axis=1)
    assert (t[:,::2]==t[:,1::2]).all()
    t=t[:,::2].copy()
    bnd=np.zeros(n,bool)
    bnd[c0[(c0>=0)&(c1<0)]]=True
    bnd[c1[(c1>=0)&(c0<0)]]=True
    ix=(c0>=0)&(c1>=0)
    links=(c0[ix],c1[ix])
    X,Y=xy[t,0],xy[t,1]
    area=.5*abs((X[:,1]-X[:,0])*(Y[:,2]-Y[:,0])-(X[:,2]-X[:,0])*(Y[:,1]-Y[:,0]))
    assert area.min()>0 and abs(area.sum()-2.e-4)<1.e-13
    x,y=X.mean(axis=1),Y.mean(axis=1)
    lower=Y.min(axis=1)<HOLD
    radii=np.sqrt(np.max((X-x[:,None])**2+(Y-y[:,None])**2,axis=1))
    return N,pool,t,xy,area,x,y,radii,bnd,lower,links,fc,nface
def reserve(mask,links,n):
    i,j=links
    for _ in range(n):
        a=i[mask[j]]; b=j[mask[i]]
        mask[a]=mask[b]=True
    return mask
def stars(t,xy,lock):
    """Disjoint vertex stars. Each parent is a strictly convex union of 4..8 children."""
    deg=np.bincount(t.ravel(),minlength=len(xy)).astype('i4')
    valid=(deg>=4)&(deg<=8)
    valid[t[lock].ravel()]=False
    # A unique integer order, biased towards six-way stars.
    key=np.random.default_rng(12).permutation(len(xy)).astype('i4')+1
    key+=(3-np.abs(deg-6))*len(xy)
    selected=np.zeros(len(xy),bool)
    while valid.any():
        p=np.where(valid,key,0)
        best=p[t].max(axis=1)
        drop=np.zeros_like(valid)
        for col in t.T:
            drop[col[p[col]<best]]=True
        winners=valid & ~drop
        assert winners.any()
        selected|=winners
        valid[t[winners[t].any(axis=1)].ravel()]=False
    assert selected[t].sum(axis=1).max()<=1
    idx,where=np.nonzero(selected[t])
    cen=t[idx,where]
    o=cen.argsort()
    idx=idx[o].astype('i4'); cen=cen[o]
    v=np.flatnonzero(selected)
    off=np.cumsum(deg[v])-deg[v]
    parent=np.full(len(t),-1,'i4')
    counts={};bad=0
    for k in range(4,9):
        s=v[deg[v]==k]
        if not s.size: continue
        cells=idx[off[deg[v]==k,None]+np.arange(k)]
        ring=np.sort(t[cells].reshape(len(s),3*k),axis=1)
        ring=ring[ring!=s[:,None]].reshape(len(s),2*k)
        assert (ring[:,::2]==ring[:,1::2]).all()
        q=xy[ring[:,::2]]-xy[s,None]
        a=np.argsort(np.arctan2(q[:,:,1],q[:,:,0]),axis=1)
        pts=q[np.arange(len(q))[:,None],a]
        edges=np.roll(pts,-1,axis=1)-pts
        nxt=np.roll(edges,-1,axis=1)
        cross=edges[:,:,0]*nxt[:,:,1]-edges[:,:,1]*nxt[:,:,0]
        ok=(cross>0).all(axis=1)
        # Independently verify parent polygon equals child triangle sum.
        qa=xy[t[cells]]
        u=qa[:,:,1]-qa[:,:,0];w=qa[:,:,2]-qa[:,:,0]
        sums=abs(u[:,:,0]*w[:,:,1]-u[:,:,1]*w[:,:,0]).sum(axis=1)
        hull=(pts[:,:,0]*edges[:,:,1]-pts[:,:,1]*edges[:,:,0]).sum(axis=1)
        ok &= np.isclose(sums,hull,atol=1.e-22,rtol=1.e-12)
        counts[str(k)]=int(ok.sum());bad+=int((~ok).sum())
        parent[cells[ok]]=s[ok,None]
    assert (parent[lock]==-1).all()
    return parent,counts,bad
def activate(star,hold,nn):
    marked=np.zeros(nn,bool)
    ids=star[hold]
    marked[ids[ids>=0]]=True
    coarse=(star>=0)&~marked[star]
    keys=np.where(coarse,star,nn+np.arange(len(star),dtype='i4'))
    exists=np.bincount(keys,minlength=nn+len(star))>0
    return (exists.cumsum(dtype='i4')-1)[keys],coarse
def reduce_map(mapping,area,x,y,links):
    i,j=links
    a,b=mapping[i],mapping[j]
    keep=(a!=b)
    p,q=a[keep],b[keep]
    A=np.bincount(mapping,area)
    X=np.bincount(mapping,area*x)/A
    Y=np.bincount(mapping,area*y)/A
    assert np.all(A>0)
    # Unweighted LS using original subfaces and coarse neighbour positions.
    dx,dy=X[q]-X[p],Y[q]-Y[p]
    def score(w):
        return np.bincount(p,w,minlength=len(A))+np.bincount(q,w,minlength=len(A))
    mx=score(dx*dx);my=score(dy*dy);mxy=score(dx*dy)
    det=mx*my-mxy*mxy
    def reconstruct(z):
        base=np.bincount(mapping,area*z)/A
        J=base[q]-base[p]
        rx=score(J*dx);ry=score(J*dy)
        gx=(my*rx-mxy*ry)/np.where(det>0,det,1.)
        gy=(mx*ry-mxy*rx)/np.where(det>0,det,1.)
        corr=gx[mapping]*(x-X[mapping])+gy[mapping]*(y-Y[mapping])
        # Ensure the volume integral of corrections vanishes on each parent.
        corr-= (np.bincount(mapping,corr*area)/A)[mapping]
        return base[mapping],corr
    return A,p,q,keep,reconstruct
def projection(mapping,coarse,z,area,reconstruct):
    pc,corr=reconstruct(z)
    pc[~coarse]=z[~coarse]
    corr[~coarse]=0.
    def stats(h):
        e=h-z
        assert np.array_equal(h[~coarse],z[~coarse])
        return dict(max_abs=float(abs(e).max()),integral_diff=float(area@e),
                    rel_l2=float(np.sqrt(area@(e*e)/max(1.e-100,area@(z*z)))),
                    rms=float(np.sqrt(area@(e*e)/area.sum())),
                    changed=int(np.count_nonzero(e)))
    # For comparison only. Untouched fine values can be restored exactly
    # at a frozen instant by storing them separately during agglomeration.
    return dict(constant=stats(pc),linear=stats(pc+corr))
def marker(pitch,x,y,r,kind):
    """Diagnostic masks, not predicted bubble shapes."""
    if kind=='clear':return np.zeros_like(x,bool)
    if kind=='pair':
        # Both pits and the full liquid strip between them remain resolved.
        return np.hypot(np.maximum(abs(x)-pitch*.0005,0.),y-.0014)<=.00185+r
    cy={'join':.002,'rise':.0055,'exit':.0085}[kind]
    return np.hypot(x,y-cy)<=.00245+r
def run(prefix,pitch,target):
    target.mkdir(exist_ok=True,parents=True)
    cas=Path(str(prefix)+'.cas.h5');dat=Path(str(prefix)+'.dat.h5')
    out=dict(pitch=pitch,cas=digest(cas),dat=digest(dat),generator=digest(Path(__file__)))
    with h5py.File(cas) as c,h5py.File(dat) as d:
        n,pool,tri,xy,V,x,y,radii,bnd,lower,links,fc,nf=geometry(c)
        n0=pool.start
        res=d['results/1']
        W=res['phase-1/faces/SV_UDM_I']
        ids=np.concatenate([np.arange(fc[k].start,fc[k].stop) for k in [35,38,39]])
        wall=np.zeros((len(ids),72))
        for b in W.values():
            lo,hi=int(b.attrs['minId'][0])-1,int(b.attrs['maxId'][0])
            q=(ids>=lo)&(ids<hi)
            if q.any():wall[q]=b[ids[q]-lo]
        assert np.isfinite(wall).all() and np.unique(wall[:,48]).size==1
        t=float(wall[0,24]);step=int(wall[0,48])
        assert (wall[:,31]==(72231 if pitch==2 else 72331)).all()
        assert abs(wall[:,24]-t).max()<1.e-12 and t>=.1-1.e-12
        out.update(step=step,time_s=t,wall_udm_SHA=hashlib.sha256(wall.tobytes()).hexdigest(),wall_faces=len(wall),film_max_m=float(wall[:,20].max()),active_wall_faces=int((wall[:,20]>0).sum()))
        c1=res['phase-1/cells']
        av=read(res['phase-3/cells/SV_VOF'],n)
        rho=read(c1['SV_DENSITY'],n)
        A=av[pool]
        own=(A!=0)
        guard=reserve(own.copy(),links,4)
        forbidden=guard|reserve(bnd.copy(),links,2)|lower
        start=time.perf_counter()
        star,counts,bad=stars(tri,xy,forbidden)
        out.update(build_s=time.perf_counter()-start,cells=n,pool_cells=len(V),counts=counts,skipped_nonconvex=bad,held_pool=int(forbidden.sum()))
        nn=len(xy)
        del xy,tri
        rows={}
        for case in ['pair','join','rise','exit','clear']:
            start=time.perf_counter()
            hold=marker(pitch,x,y,radii,case)|guard
            ix,active=activate(star,hold,nn)
            t1=time.perf_counter()
            vol,p,q,safe,recon=reduce_map(ix,V,x,y,links)
            assert not np.any(active[forbidden|hold])
            rows[case]=dict(cells=len(vol)+n0,kept_fraction=(len(vol)+n0)/n,faces=nf-len(safe)+int(safe.sum()),
                            volume_error=float(vol.sum()-V.sum()),mark_s=t1-start,operator_setup_s=time.perf_counter()-t1)
            if case!='clear':del recon,p,q,safe,ix,active
        out['masks']=rows
        assert (A[active]==0).all() and np.ptp(rho[pool][active])==0.
        out.update(max_alpha_error=0.,vapor_area_change_m2=0.,wall_history_changed=0,zone_125_152_179_affected=0)
        out['project']={}
        identical=np.ones(len(vol),bool)
        for nm in ['SV_U','SV_V','SV_P','SV_T']:
            z=read(c1[nm],n)[pool]
            assert np.isfinite(z).all()
            out['project'][nm]=projection(ix,active,z,V,recon)
            high=np.full(len(vol),-np.inf)
            low=np.full(len(vol),np.inf)
            np.maximum.at(high,ix,z);np.minimum.at(low,ix,z)
            identical&=high==low
            out[nm+'_same_member_count']=int(identical[ix].sum())
        counts2=np.bincount(ix)
        out['strictly_mergeable_parent_groups']=int(np.count_nonzero((counts2>1)&identical))
        out['strict_cells']=n-int((counts2[identical]-1).sum())
        # Exact sum of original fluxes into each coarse cell. Coarse diagonal
        # and gradients would still need recomputation by a solver.
        g=read(res['phase-1/faces/SV_VFLUX'],nf)
        faces=c['meshes/1/faces']
        c0=read(faces['c0'],nf,dtype='i4')-n0-1
        c1_=read(faces['c1'],nf,dtype='i4')-n0-1
        inner=(c0>=0)&(c1_>=0)
        i,j=links;flux=g[inner];cf=flux[safe]
        def div(u,v,w,N):
            return np.bincount(u,w,minlength=N)-np.bincount(v,w,minlength=N)
        verify=np.bincount(ix,div(i,j,flux,len(V)))-div(p,q,cf,len(vol))
        out.update(interior_flux_sum_roundoff=float(abs(verify).max()))
        curves=[[],[]]
        for k in range(13):
            for sel in (k%2,1-k%2):
                args=(p,q,cf,len(vol)) if sel else (i,j,flux,len(V))
                start=time.perf_counter();div(*args);w=time.perf_counter()-start
                if k:curves[sel].append(w)
        out['div_s']=[float(np.median(a)) for a in curves]
        out['div_ratio']=out['div_s'][0]/out['div_s'][1]
        # Save only the immutable, reversible child map, not any private state.
        np.savez_compressed(target/'parents.npz',pool_start=n0,star=star,cell_map=ix,area=V)
    data=json.dumps(out,indent=2,allow_nan=False)
    (target/'check.json').write_text(data,encoding='utf-8')
    print(data,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('prefix',type=Path)
    p.add_argument('pitch',type=int,choices=(2,3))
    p.add_argument('out',type=Path)
    a=p.parse_args()
    run(a.prefix,a.pitch,a.out)
