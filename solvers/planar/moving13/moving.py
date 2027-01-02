"""Measure local remapping and FV interior-flux compression on a fixed CFF mesh.
This is an operator benchmark, not an advective model or a CFD simulation.
"""
from frames import np,h5py,Path,argparse,json,sys,time,headroom
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
import psutil,gc,hashlib,csv
clock=time.perf_counter
EXPAND=(.00110,.00075,.00235) # allowed left/right, down, up distances per geometry interval
LOOPS=16
REPEATS=3

def load(q):
    sys.path.insert(0,str(q.far_path.resolve()))
    import far
    cas=Path(str(q.prefix)+'.cas.h5')
    dat=Path(str(q.prefix)+'.dat.h5')
    checks=json.loads((q.parent_dir/'check.json').read_bytes())
    assert checks['cas']==far.digest(cas) and checks['dat']==far.digest(dat)
    with h5py.File(cas) as cf,h5py.File(dat) as df:
        n,pool,tri,xy,V,x,y,radii,bnd,lower,links,fc,nf=far.geometry(cf)
        f=cf['meshes/1/faces']
        start=far.zones(cf['meshes/1/cells'])[125].stop
        i,j=links;n0=pool.start
        c0=far.read(f['c0'],nf,dtype='i4')-n0-1
        c1=far.read(f['c1'],nf,dtype='i4')-n0-1
        inner=(c0>=0)&(c1>=0)
        assert np.array_equal(c0[inner],i) and np.array_equal(c1[inner],j)
        flux=far.read(df['results/1/phase-1/faces/SV_VFLUX'],nf)[inner]
        P=far.read(df['results/1/phase-1/cells/SV_P'],n)[pool]
        T=far.read(df['results/1/phase-1/cells/SV_T'],n)[pool]
        A=far.read(df['results/1/phase-3/cells/SV_VOF'],n)[pool]
        nn=len(xy)
        del xy,tri,c0,c1,inner
    with np.load(q.parent_dir/'parents.npz') as p:
        assert p['pool_start']==n0 and np.array_equal(p['area'],V)
        star=p['star'].copy()
    lock=lower|far.reserve(bnd.copy(),links,2)
    assert np.all(star[lock]<0)
    near=np.empty((len(V),3),'i4')
    a=np.r_[i,j];b=np.r_[j,i];deg=np.bincount(a,minlength=len(V))
    assert np.all(deg<=3) and np.all(deg>0)
    edge=np.r_[a,np.repeat(np.arange(len(V),dtype='i4'),3-deg)]
    tail=np.r_[b,np.repeat(np.arange(len(V),dtype='i4'),3-deg)]
    near[:]=tail[np.argsort(edge)].reshape(-1,3)
    return dict(n=n,start=start,n0=n0,pool=pool,V=V,x=x,y=y,r=radii,i=i,j=j,near=near,lock=lock,
                t=T,a=A,p=P,star=star,nn=nn,flux=flux,checks=checks)

def real_frames(q,m):
    """Reorder the online snapshots by coordinates; keep face arrays entirely outside the coarse map."""
    directory=q.prefix.parents[1]
    frames=[];wallcheck=[]
    from scipy.spatial import cKDTree
    pos=np.c_[m['x'],m['y']]
    idx=None;lastgrid=None;latched=None
    for step in (101,104,105):
        label=f'{step:08d}'
        row=json.loads((directory/'stats'/(label+'.json')).read_bytes())
        with np.load(directory/'grids'/(row['grid']+'.npz')) as g:
            z=g['zone'];vol=g['volume'];pts=g['x_m'];area=g['length_m']
            walls=g['wall_zone'];xyz=g['wall_xyz_m']
        assert (z==206).sum()==len(pos) and len(z)==m['n']
        if lastgrid!=row['grid']:
            ids=np.flatnonzero(z==206)
            distance,p=cKDTree(pts[ids]).query(pos,workers=1)
            assert distance.max()<1e-12 and len(np.unique(p))==len(pos)
            idx=ids[p];lastgrid=row['grid']
            assert np.allclose(vol[idx],m['V'],rtol=1e-11,atol=1e-21)
        with np.load(directory/'fields'/(label+'.npz')) as f,np.load(directory/'wall'/(label+'.npz')) as w:
            for g in (w,f):
                assert int(g['step'].item())==step and abs(float(g['time_s'].item())-row['time_s'])<1e-13
                assert str(g['grid'])==row['grid']
            a=f['alpha_v'];T=f['T_K'];W=w['udm20_48']
            assert W.shape==(29,len(area)) and W.shape[1]==m['checks']['wall_faces']
            assert np.isfinite(W).all() and (W[28]==step).all() and (W[11]==72031+100*m['checks']['pitch']).all()
            assert np.max(abs(W[4]-row['time_s']))<1.e-12
            assert np.isfinite(T).all() and np.isfinite(a[z!=125]).all()
            assert abs(vol[z!=125]@a[z!=125]-row['vapor_m2'])<1.e-18
            assert abs(vol[idx]@a[idx]-row['pit_outside_m2'])<1.e-18
            assert abs(np.sum(W[12])-row['film_evap_cum_kg_m'])<1.e-20
            assert abs(area@(W[0]*W[22])-row['film_kg_m'])<1.e-20
            for k in (35,38,39):
                sub=walls==k
                assert abs(np.average(W[16,sub],weights=area[sub])-row[f'Tw{k}_K'])<1.e-9
            if step==104:
                assert np.array_equal(a[idx],m['a'])
                assert np.max(abs(T[idx]-m['t']))<1.e-10
                latched=W.copy()
            frozen=''.join(hashlib.sha256(t.tobytes()).hexdigest() for t in [W,walls,xyz,area])
            check=dict(step=step,time_s=row['time_s'],vapor_m2=row['vapor_m2'],pool_m2=row['pit_outside_m2'],
                       attached=row['attached'],detached=row['detached'],wall_faces=len(area),
                       active_faces=int(np.count_nonzero(W[0]>0)),film_kg_m=row['film_kg_m'],clock_ok=True)
            wallcheck.append(check)
            frames.append((label,a[idx].copy(),T[idx].copy(),(W,walls,xyz,area,frozen)))
    return frames,wallcheck

def make_test(q,m,real):
    with np.load(q.out/'frames.npz') as d:
        assert d['cas_sha'].item()==m['checks']['cas'] and d['dat_sha'].item()==m['checks']['dat']
        a=d['alpha'];labels=d['labels']
    assert a.shape==(8,m['n']-m['start'])
    assert np.array_equal(a[:,:m['n0']-m['start']],np.broadcast_to(a[0,:m['n0']-m['start']],(8,m['n0']-m['start'])))
    return [(str(k),alpha[-len(m['V']):],m['t'],real[1][-1]) for k,alpha in zip(labels,a)]

def branch(alpha,m):
    ids=np.flatnonzero(alpha>=.5)
    if not len(ids):return []
    table=np.full(len(alpha),-1,'i4')
    table[ids]=np.arange(len(ids),dtype='i4')
    e=table[m['near'][ids]];a,b=np.nonzero(e>=0)
    G=csr_matrix((np.ones(len(a),'i1'),(a,e[a,b])),shape=(len(ids),len(ids)))
    n,idx=connected_components(G,directed=False)
    return [ids[idx==k] for k in range(n)]

def marker(a,m):
    # No lookup of the next frame. The motion envelope is an externally supplied bound.
    parts=branch(a,m)
    seen=a>0
    if not seen.any():return seen,0,0,seen
    x=m['x'];y=m['y'];r=m['r'];near=m['near']
    band=seen.copy();wave=np.flatnonzero(seen)
    for _ in range(4):
        edge=near[wave].ravel()
        wave=np.unique(edge[~band[edge]])
        band[wave]=True
    left=(x[seen]-r[seen]).min();right=(x[seen]+r[seen]).max()
    low=(y[seen]-r[seen]).min();high=(y[seen]+r[seen]).max()
    side,down,up=EXPAND
    keep=((x+r>=left-side)&(x-r<=right+side)&(y+r>=low-down)&(y-r<=high+up))
    # Union bounding rectangle protects liquid between branches, including a thin film.
    keep|=band
    bridge=0
    if len(parts)==2:
        l,b=sorted(parts,key=lambda h:x[h].mean())
        gap=(x>x[l].max())&(x<x[b].min())&(y>max(y[l].min(),y[b].min()))&(y<min(y[l].max(),y[b].max()))&(a<.5)
        bridge=int(gap.sum())
        assert keep[gap].all()
    return keep,len(parts),bridge,band

def topology(keep,m,old):
    import far
    xx,coarse=far.activate(m['star'],keep,m['nn'])
    if old is not None and np.array_equal(coarse,old[1]):return old,0
    i=m['i'];j=m['j']
    p=xx[i];q=xx[j];use=p!=q
    area=np.bincount(xx,m['V'])
    assert np.all(area>0) and abs(area.sum()-m['V'].sum())<1e-15
    return (xx,coarse,area,p[use].astype(np.intp),q[use].astype(np.intp),m['flux'][use]),1

def divergence(p,q,f,n):
    return np.bincount(p,f,minlength=n)-np.bincount(q,f,minlength=n)

def project(topo,m,a,T):
    xx,coarse,V,p,q,f=topo
    # Critical guards. Aggregating only pure liquid means projected alpha is exact.
    if np.any(a[coarse]!=0) or np.any(coarse[m['lock']]):raise RuntimeError('protected child was aggregated')
    av=np.bincount(xx,m['V']*a)/V;tv=np.bincount(xx,m['V']*T)/V
    # Exact copy outside parents rather than round-tripping singletons.
    idx=~coarse;av[xx[idx]]=a[idx];tv[xx[idx]]=T[idx]
    return av,tv

def examine(a,T,h,topo,band,m,pre,nxt):
    import far
    xx,coarse,V,p,q,f=topo
    av,tv=project(topo,m,a,T)
    orig=a@m['V'];mapped=av@V
    assert np.array_equal(av[xx],a) and abs(mapped-orig)<1.e-18
    assert not coarse[band].any() and np.array_equal(tv[xx][band],T[band])
    ex=far.reserve((a>0).copy(),(m['i'],m['j']),4)
    assert np.array_equal(band,ex)
    W,walls,xy,area,sha=h
    assert sha==''.join(hashlib.sha256(t.tobytes()).hexdigest() for t in [W,walls,xy,area])
    assert not np.any(coarse[m['lock']])
    # Independently check the *next* field after scheduling. A missed cell fails the run.
    nc=miss=naive=0
    if nxt is not None:
        future=far.reserve((nxt>0).copy(),(m['i'],m['j']),4)
        nc=int(future.sum());miss=int(np.count_nonzero(coarse&future))
        bare=far.activate(m['star'],band,m['nn'])[1]
        naive=int(np.count_nonzero(bare&future));assert miss==0
    e=tv[xx]-T
    pbase=np.bincount(xx,m['V']*m['p'])/V
    dp=abs(pbase[xx][coarse]-m['p'][coarse])
    ref=divergence(m['i'],m['j'],m['flux'],len(a))
    coarse_sum=divergence(p,q,f,len(V))
    dif=abs(np.bincount(xx,ref)-coarse_sum).max()
    assert dif<1e-11*max(abs(ref).max(),1.e-20)
    return dict(cells=len(V)+m['n0'],active_pool=len(V),coarse_children=int(coarse.sum()),guard_cells=int(ex.sum()),
                refined=int((pre&~coarse).sum()) if pre is not None else 0,coarsened=int((~pre&coarse).sum()) if pre is not None else int(coarse.sum()),
                mixed=int(np.count_nonzero((a>0)&(a<1))),pool_vapor_m2=float(orig),vapor_area_error_m2=float(abs(orig-mapped)),
                alpha_max_error=float(abs(av[xx]-a).max()),protected_T_max_K=float(abs(e[band]).max(initial=0)),
                full_T_max_K=float(abs(e).max()),full_T_integral_abs_Km2=float(abs(m['V']@e)),
                frozen_P_max_Pa=float(dp.max(initial=0)),wall_bypass_equal=True,interior_flux_balance_max=float(dif),
                next_band=nc,next_band_missed=miss,naive_missed=naive)

def bench(q,m,frames,real):
    i=m['i'].astype(np.intp);j=m['j'].astype(np.intp);n=len(m['V'])
    # Static coarse/fine corridor reserves the entire vertical path in the middle 8 mm.
    corridor=(abs(m['x'])<=.004+m['r'])
    names=['fine','corridor','moving']
    data={k:[] for k in names}
    logs=[]
    for z in range(REPEATS):
        headroom()
        holdmap={k:None for k in names}
        for k,(name,a,T,h) in enumerate(frames):
            times={}
            audit={}
            for selector in range(3):
                method=names[(selector+k+z)%3]
                mark=setup=transfer=0.;flag=pieces=bridge=0
                old=holdmap[method];seed=None if old is None else old[1]
                begin=clock()
                if method=='moving':
                    protect,pieces,bridge,band=marker(a,m)
                elif method=='corridor':protect=corridor
                stamp=clock();mark=stamp-begin
                if method=='fine':
                    args=(i,j,m['flux'],n)
                else:
                    if method=='moving' or old is None:
                        holdmap[method],flag=topology(protect,m,old)
                    topo=holdmap[method];xx,coarse,V,p,q_,f=topo
                    args=(p,q_,f,len(V))
                now=clock();setup=now-stamp
                if method!='fine':project(topo,m,a,T)
                t0=clock();transfer=t0-now
                for _ in range(LOOPS):
                    value=divergence(*args)
                stop=clock()
                times[method]=dict(total=stop-begin,mark=mark,setup=setup,transfer=transfer,
                                   ops=stop-t0,cells=m['n0']+args[-1],switched=flag)
                if z==0 and method=='moving':
                    nxt=frames[k+1][1] if k+1<len(frames) else None
                    audit=examine(a,T,h,topo,band,m,seed,nxt)
                    audit.update(frame=k,label=name,pool_components=pieces,gap_cells=bridge)
                if z==0 and method=='corridor':
                    raw=(a>0)
                    assert not coarse[raw].any()
            if z==0:logs.append(audit)
            for method in names:data[method].append(times[method])
    if not real:
        assert [t['pool_components'] for t in logs]==[2,2,2,1,1,1,1,1]
        assert sum(t['refined'] for t in logs)>0 and sum(t['coarsened'] for t in logs[1:])>0
        assert logs[2]['gap_cells']>0
    out=dict()
    for method,records in data.items():
        w={k:np.array([x[k] for x in records]).reshape(REPEATS,len(frames)) for k in records[0]}
        out[method]={k:float(np.median(x.sum(axis=1))) for k,x in w.items()}
        out[method]['total_trials_s']=w['total'].sum(axis=1).tolist()
        for k,row in enumerate(logs):
            row.update({method+'_'+key:float(np.median(val[:,k])) for key,val in w.items()})
    for method in ('corridor','moving'):
        out[method]['gross_ratio']=out['fine']['total']/out[method]['total']
        out[method]['op_ratio']=out['fine']['ops']/out[method]['ops']
    out['moving']['vs_corridor']=out['corridor']['total']/out['moving']['total']
    for row in logs:
        row['ratio']=row['fine_total']/row['moving_total']
    label='real' if real else 'synthetic'
    (q.out/(label+'_trials.json')).write_text(json.dumps(data,indent=2),encoding='utf8')
    with (q.out/(label+'.csv')).open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=logs[0]);w.writeheader();w.writerows(logs)
    return dict(summary=out,frames=logs)

def main():
    a=argparse.ArgumentParser()
    for k in ('prefix','parent_dir','far_path','out'):a.add_argument(k,type=Path)
    q=a.parse_args()
    st=clock();m=load(q)
    import far
    real,walls=real_frames(q,m)
    tests=make_test(q,m,real)
    print('loaded',m['n'],clock()-st,flush=True)
    out=dict(metadata=m['checks'],wall_checks=walls,
             hashes={p.name:far.digest(p) for p in [q.parent_dir/'parents.npz',q.far_path/'far.py',
                     q.out/'frames.npz',Path(__file__),Path(__file__).with_name('frames.py')]},
             setup_s=clock()-st,expand_m=EXPAND,loops=LOOPS,repeats=REPEATS)
    # Prime allocators. Timers cover per-frame processing, not archive loading or QA.
    for _ in range(3):divergence(m['i'],m['j'],m['flux'],len(m['V']))
    gc.collect()
    for name,series in [('real',real),('synthetic',tests)]:
        out[name]=bench(q,m,series,name=='real')
        print(name,out[name]['summary']['moving'],flush=True)
    mem=psutil.Process().memory_info()
    out['peak_commit_mb']=getattr(mem,'peak_pagefile',mem.vms)/1e6
    (q.out/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False),encoding='utf8')
if __name__=='__main__':main()
