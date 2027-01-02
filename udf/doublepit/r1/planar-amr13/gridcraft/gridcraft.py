"""Keep all R1 lower triangles and regenerate only the far pool on an unchanged domain."""
import sys,os,time,ctypes,re,json,hashlib,math
from pathlib import Path
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[k]='1'
def memory():
    if os.name!='nt':return
    start=time.time()
    while True:
        a=(ctypes.c_ulonglong*8)();a[0]=64
        if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(a)):raise OSError('memory query')
        if a[4]>1.2e9:break
        if time.time()-start>550:raise MemoryError('available commit below 1.2 GB')
        time.sleep(3)
memory()
import numpy as np
import gmsh as gm
Z={'cu':125,'aokeng1':179,'aokeng2':152,'liuti':206}
def sha(p):
    with p.open('rb') as h:
        a=hashlib.sha256()
        for block in iter(lambda:h.read(1048576),b''):a.update(block)
        return a.hexdigest()
def area2(x):
    a,b=(x[:,1:]-x[:,:1]).transpose(1,0,2)
    return a[:,0]*b[:,1]-a[:,1]*b[:,0]
def decode(d):
    info=json.loads((d/'mesh.json').read_bytes());grid=d/'grid.msh'
    assert info['dimension']==2 and sha(grid)==info['sha256'] and not info['bad_paths']
    nc=info['count'];zones={}
    with grid.open('rb') as f:
        for _ in range(5):next(f)
        X=np.loadtxt(f,max_rows=info['nodes']) # original SI coordinates
        for line in f:
            if not line.startswith(b'(13 '):continue
            zid,first,last,kind,dim=[int(t,16) for t in re.findall(rb'\(([^()]*)\)',line)[0].split()]
            assert dim==2
            n=last-first+1
            block=np.fromiter((int(q,16) for _ in range(n) for q in next(f).split()),dtype='i4',count=4*n).reshape(-1,4)-1
            assert next(f).strip()==b'))'
            hdr=next(f).decode().split('(')[2].split(')')[0].split()
            assert int(hdr[0])==zid
            zones[hdr[2]]=(zid,kind,hdr[1],block)
    f=np.concatenate([h[3] for h in zones.values()])
    right=f[f[:,3]>=0]
    c=np.r_[f[:,2],right[:,3]]
    assert np.array_equal(np.bincount(c,minlength=nc),np.full(nc,3))
    tri=np.r_[f[:,0],right[:,1]][np.argsort(c,kind='stable')].reshape(-1,3)
    flip=area2(X[tri])<0
    tri[flip]=tri[flip,::-1]
    assert (area2(X[tri])>0).all()
    return info,X,tri,zones
def partition(X,tri,zones,h,n):
    y=X[tri,1]*1e3
    keep=(y.mean(axis=1)<h)|(y.min(axis=1)<=.80)
    F=zones['interior:liuti'][3]
    seams=F[keep[F[:,2]]!=keep[F[:,3]],:2]
    adj={}
    for i,j in seams:
        adj.setdefault(i,[]).append(j);adj.setdefault(j,[]).append(i)
    ends=[i for i,v in adj.items() if len(v)==1]
    assert len(ends)==2 and all(len(v)<=2 for v in adj.values()),'branched cut'
    path=[min(ends,key=lambda i:X[i,0])]
    while True:
        nxt=[j for j in adj[path[-1]] if len(path)==1 or j!=path[-2]]
        if not nxt:break
        path.append(nxt[0])
    assert len(path)==len(seams)+1 and np.allclose(X[path[::len(path)-1],0],[-.01,.01])
    Y=X[path]*1000;core=Y[abs(Y[:,0])<=n/2+2.1,1]
    print('seam',n,len(path),Y[:,1].min(),Y[:,1].max(),'core',core.min(),core.max(),'kept',keep.sum(),flush=True)
    return keep,np.asarray(path)
def upper(X,path,n,size):
    gm.initialize(['mesh'],readConfigFiles=False)
    try:
        gm.model.add('upper')
        g=gm.model.geo;m=gm.model.mesh
        for k,v in [('General.Terminal',0),('General.NumThreads',1),('Mesh.MeshSizeFromPoints',0),('Mesh.MeshSizeExtendFromBoundary',0),('Mesh.MeshSizeFromCurvature',0),('Mesh.Algorithm',6),('Mesh.Smoothing',7),('Mesh.Optimize',1),('Mesh.RandomSeed',1)]:
            gm.option.setNumber(k,v)
        pts=[g.addPoint(x,y,0.) for x,y in np.vstack([X[path]*1e3,[[10.,10.],[-10.,10.]]])]
        lines=[g.addLine(a,b) for a,b in zip(pts,pts[1:]+pts[:1])]
        surf=g.addPlaneSurface([g.addCurveLoop(lines)]);g.synchronize()
        for k in lines[:len(path)-1]:m.setTransfiniteCurve(k,2)
        def spacing(dim,tag,x,y,z,lc):
            lateral=max(abs(x)-n*.5-2.1,0.)
            seed=min(.46,.020+.045*lateral,.032+.060*lateral,.060+.105*max(abs(x)-5.,0.))
            return min(.46,size+.18*lateral,seed+.13*max(0.,y-.92))
        m.setSizeCallback(spacing)
        m.generate(2)
        tags,flat,_=m.getNodes()
        V=np.zeros((1+int(tags.max()),2));V[tags]=flat.reshape(-1,3)[:,:2]*.001
        k,_,els=m.getElements(2,surf);assert list(k)==[2];t=els[0].astype('i4').reshape(-1,3)
        seam=np.array([m.getNodes(0,p)[0][0] for p in pts[:len(path)]],dtype='i4')
        assert np.abs(V[seam]-X[path]).max()<1.e-15
        free=np.setdiff1d(tags.astype('i4'),seam)
        idx=np.full(len(V),-1,'i4');idx[seam]=path;idx[free]=len(X)+np.arange(len(free))
        q=idx[t];assert q.min()>=0
        return np.vstack((X,V[free])),q
    finally:gm.finalize()
if __name__=='__main__' and sys.argv[1]=='test':
    for d in sys.argv[2:]:
        info,X,tri,zones=decode(Path(d));n=info['pitch_mm'];keep,path=partition(X,tri,zones,.90,n)
        Y,t=upper(X,path,n,.0618);print('mesh',len(t),len(t)+keep.sum(),'area2',area2(Y[t]).min(),flush=True)
    sys.exit()
def assemble(X,tri,zones,keep,path,uppertri):
    # First retain all faces in the old order, including coupled faces, then
    # append only new pool faces to their original zones.
    nc=len(tri);offset=int(keep.sum())
    cidx=np.full(nc+1,-1,'i4');cidx[:-1][keep]=np.arange(offset)
    ne=len(uppertri);e=np.vstack([uppertri[:,[0,1]],uppertri[:,[1,2]],uppertri[:,[2,0]]])
    ci=offset+np.tile(np.arange(ne,dtype='i4'),3)
    key=np.minimum(e[:,0],e[:,1]).astype(np.int64)*len(X)+np.maximum(e[:,0],e[:,1])
    order=np.argsort(key,kind='stable');key=key[order];ci=ci[order];e=e[order]
    pair=np.flatnonzero(key[:-1]==key[1:])
    assert (np.diff(pair)>1).all() and (e[pair]==e[pair+1,::-1]).all()
    interior=np.column_stack([e[pair],ci[pair],ci[pair+1]])
    single=np.ones(len(e),bool);single[pair]=single[pair+1]=False
    single=np.flatnonzero(single)
    seams={(min(i,j),max(i,j)) for i,j in zip(path,path[1:])}
    found={};border={'side_left':[],'side_right':[],'outlet':[]}
    for k in single:
        u,v=e[k];edge=(min(u,v),max(u,v))
        if edge in seams:
            found[edge]=ci[k];continue
        if np.max(abs(X[[u,v],1]-.01))<1.e-14:name='outlet'
        elif np.max(abs(X[[u,v],0]+.01))<1.e-14:name='side_left'
        elif np.max(abs(X[[u,v],0]-.01))<1.e-14:name='side_right'
        else:raise ValueError(('unmatched face',u,v))
        border[name].append((u,v,ci[k],-1))
    assert set(found)==seams
    faces={}
    for name,(zid,bc,kind,rows) in zones.items():
        local=cidx[rows[:,2]]>=0;other=cidx[rows[:,3]]>=0
        sl=local|other;F=rows[sl].copy()
        F[:,2:]=cidx[F[:,2:]]
        if name=='interior:liuti':
            match=np.flatnonzero((local!=other)[sl])
            assert len(match)==len(seams)
            for j in match:
                u,v=F[j,:2];F[j,2 if F[j,2]<0 else 3]=found.pop((min(u,v),max(u,v)))
            F=np.vstack([F,interior])
        if name in border:F=np.vstack([F,np.asarray(border[name],'i4')])
        if name not in border and name!='interior:liuti':
            assert np.array_equal(F,rows) or (np.array_equal(F[:,:2],rows[:,:2]) and np.array_equal(F[:,2:],cidx[rows[:,2:]]))
        assert F[:,2].min()>=0 and np.all((F[:,3]>=0)==(kind=='interior' or name.startswith('keng')))
        faces[name]=F
    assert not found
    t=np.vstack((tri[keep],uppertri))
    used=np.unique(t);mapping=np.full(len(X),-1,'i4');mapping[used]=np.arange(len(used))
    V=X[used];t=mapping[t]
    assert len(np.unique(V,axis=0))==len(V)
    for name,F in faces.items():
        F[:,:2]=mapping[F[:,:2]];assert F[:,:2].min()>=0
    assert np.array_equal(V[t[:offset]],X[tri[keep]])
    return V,t,faces
def quality(info,X,t,faces,path,keep,oldX,size,h):
    n=info['pitch_mm'];p=info.copy();p['counts']=info['counts'].copy()
    p['counts']['liuti']-=int((~keep).sum());p['counts']['liuti']+=len(t)-int(keep.sum())
    z=np.repeat(np.array(list(Z.values()),'i2'),[p['counts'][k] for k in Z])
    xy=X[t]*1.e3;area=area2(xy)*.5;c=X[t].mean(axis=1)
    assert np.min(area)>0 and len(z)==len(t)
    measure={k:float(area[z==i].sum()) for k,i in Z.items()}
    assert max(abs(measure[k]-info['measure'][k]) for k in Z)<1.e-9
    cos=1.;bad=0;paths={};areas={};wall=0;counts=np.zeros(len(t),'i4')
    for name,F in faces.items():
        pt=X[F[:,:2]];a=pt[:,1]-pt[:,0];l=np.linalg.norm(a,axis=1)
        assert l.min()>0;mid=pt.mean(axis=1)
        N=np.column_stack([-a[:,1],a[:,0]])/l[:,None];areas[name]=float(l.sum()*1.e3)
        if name!='interior:liuti':assert abs(areas[name]-info['face_areas'][name])<1.e-8
        both=F[0,3]>=0
        if name.startswith(('kengbi','kengnei')):wall+=len(F)
        for j in range(2 if both else 1):
            cell=F[:,2+j];np.add.at(counts,cell,1)
            delta=c[cell]-mid
            nc=((delta*N).sum(axis=1)/np.linalg.norm(delta,axis=1))*(1-2*j)
            assert nc.min()>0,(name,j,nc.min())
            if name.startswith(('kengbi','kengnei')):
                paths[name+'_'+str(j)]=float(nc.min())
                bad+=int((nc<.5).sum())
        delta=c[F[:,2]]-(c[F[:,3]] if both else mid)
        cos=min(cos,float(((delta*N).sum(axis=1)/np.linalg.norm(delta,axis=1)).min()))
    assert np.all(counts==3) and cos>.5 and bad==0 and wall==info['wall_faces']
    assert max(abs(info['min_cos_by_side'][k]-paths[k]) for k in paths)<1.e-9
    core=abs(c[:,0]*1.e3)<=n*.5+2.1;y=c[:,1]*1.e3
    seam=oldX[path]*1.e3;mid=seam[abs(seam[:,0])<=n*.5+2.1]
    diameter=np.sqrt(area*4/np.sqrt(3))*1000
    def stats(k):
        return dict(count=int(k.sum()),eq_edge_um=np.percentile(diameter[k],[0,5,50,95,100]).tolist())
    def limits(x):return [float(x[:,1].min()),float(x[:,1].max())]
    p.update(nodes=len(X),count=len(t),wall_faces=wall,measure=measure,wall_min_cos=min(paths.values()),bad_paths=bad,min_cos_by_side=paths,
        min_normal_projection=cos,face_areas=areas,min_cell=float(area.min()),generator=sha(Path(__file__)),gmsh=gm.__version__,
        parent_grid_sha256=info['sha256'],retained=int(keep.sum()),retained_exact=True,core_seam_mm=limits(mid),seam_mm=limits(seam),
        cut_mm=h,far_size_mm=size,retained_min_y_mm=.8,statistics=dict(pits=stats((z==179)|(z==152)),mouths=stats(core&(y>=0)&(y<.8)),transition=stats(core&(y>=.8)&(y<1.6)),rise=stats(core&(y>=1.6))))
    return p,z
def write(out,p,X,t,faces,z,zones):
    out.mkdir(exist_ok=False,parents=True)
    grid=out/'grid.msh'
    with grid.open('x',encoding='ascii') as f:
        def line(x):print(x,file=f)
        line('(2 2)')
        line(f'(10 (0 1 {len(X):x} 0 2))\n(12 (0 1 {len(t):x} 0))\n(13 (0 1 {sum(len(a) for a in faces.values()):x} 0))')
        line(f'(10 (1 1 {len(X):x} 1 2)(')
        np.savetxt(f,X,fmt='%.17g');line('))')
        j=1
        for name,zid in Z.items():
            h=j+p['counts'][name]-1
            line(f'(12 ({zid:x} {j:x} {h:x} {"11" if name=="cu" else "1"} 1))')
            line(f'(39 ({zid} {"solid" if name=="cu" else "fluid"} {name} 1)())')
            j=h+1
        j=1
        for name,F in faces.items():
            zid,b,kind,_=zones[name]
            line(f'(13 ({zid:x} {j:x} {j+len(F)-1:x} {b} 2)(')
            np.savetxt(f,F+1,fmt='%x')
            line(f'))\n(39 ({zid} {kind} {name} 1)())');j+=len(F)
    p['sha256']=sha(grid)
    np.savez_compressed(out/'cells.npz',tri=(X[t]*1.e3).astype('f4'),zones=z)
    (out/'mesh.json').write_text(json.dumps(p,indent=2),encoding='utf8')
    _,coords,q,_=decode(out)
    assert np.array_equal(X,coords) and np.array_equal(np.sort(t,axis=1),np.sort(q,axis=1))
    print('READY',out,p['count'],p['wall_faces'],p['min_normal_projection'],p['sha256'],flush=True)
def generate(d,out,h=.90,size=.0618):
    info,X,tri,zones=decode(d);n=info['pitch_mm']
    keep,path=partition(X,tri,zones,h,n)
    V,b=upper(X,path,n,size)
    nodes,t,faces=assemble(V,tri,zones,keep,path,b)
    p,z=quality(info,nodes,t,faces,path,keep,X,size,h)
    print(n,p['count'],p['min_normal_projection'],p['statistics'],flush=True)
    if out is not None:write(out,p,nodes,t,faces,z,zones)
if __name__=='__main__':
    generate(Path(sys.argv[1]),None if sys.argv[2]=='probe' else Path(sys.argv[2]))

