"""CFF leaf topology for CV4 tetrahedra, including subdivided interior faces."""
from meshread import np,h5py,span,unpack,topo
from engine import require


def tet_nodes(xyz,ids,left,right,n):
    two=right>=0
    cell=np.r_[left,right[two]]
    face=np.r_[np.arange(len(left),dtype='i4'),np.flatnonzero(two).astype('i4')]
    count=np.bincount(cell,minlength=n)
    require(count.min()>=4 and count.max()<=64,'invalid active face count')
    by=face[np.argsort(cell,kind='stable')]
    begin=count.cumsum()-count
    out=np.empty((n,4),dtype='i4')
    for k in np.unique(count):
        indices=np.flatnonzero(count==k)
        for start in range(0,len(indices),20000):
            take=indices[start:start+20000]
            verts=ids[by[begin[take,None]+np.arange(k)]].reshape(len(take),-1)
            if k==4:
                verts.sort(1)
                require(np.array_equal(verts,np.repeat(verts[:,::3],3,axis=1)),'not tetrahedral')
                out[take]=verts[:,::3];continue
            # Recover extreme vertices, excluding hanging points on edges and faces.
            pts=xyz[verts];idx=np.arange(len(take))
            length=lambda x:np.einsum('...i,...i->...',x,x)
            first=length(pts-pts.mean(1,keepdims=True)).argmax(1)
            diff=pts-pts[idx,first,None,:]
            second=length(diff).argmax(1)
            normal=np.cross(diff,diff[idx,second,None,:])
            third=length(normal).argmax(1)
            fourth=abs(np.einsum('ijk,ik->ij',diff,normal[idx,third])).argmax(1)
            out[take]=verts[idx[:,None],np.stack([first,second,third,fourth],1)]
            q=xyz[out[take]]
            bary=diff@np.linalg.inv(q[:,1:]-q[:,:1])
            require(bary.min()>-1e-7 and bary.sum(2).max()<1.0000001,'non-tetrahedral hanging cell')
    return out

def geometry(case):
    with h5py.File(case) as f:
        m=f['meshes/1'];c=m['cells'];fs=m['faces']
        fz=topo(fs['zoneTopology']);cz=topo(c['zoneTopology'])
        N=max(v.stop for v in cz.values());nf=max(v.stop for v in fz.values())
        z=np.zeros(N,'i4')
        for k in (125,179,152,206):z[cz[k]]=k
        live=z!=0;parent=np.full(N,-1,'i4')
        if 'tree' in c:
            for b in c['tree'].values():
                counts=b['nkids'][:];ii=np.arange(N,dtype='i4')[span(b)]
                require(np.all((counts==8)|(counts==0)),'non-octet hierarchy')
                live[ii[counts>0]]=False
                parent[b['kids'][:].astype('i4')-1]=np.repeat(ii,counts)
        active=np.flatnonzero(live).astype('i4')
        n=len(active);ci=np.full(N,-1,'i4');ci[active]=np.arange(n)
        require(n>=341071 and n<=1400000,'unexpected active size')
        par=parent[active];lev=np.zeros(n,'i2');p=par.copy()
        while (p>=0).any():
            sel=p>=0;lev[sel]+=1;require(lev.max()<=12,'invalid tree depth');p[sel]=parent[p[sel]]
        require(np.sum(parent>=0)%8==0 and n==341071+7*(np.sum(parent>=0)//8),'tree count')
        xyz=unpack(m['nodes/coords'],int(max(m['nodes/zoneTopology/maxId'][:])))
        ids=np.full((nf,3),-1,'i4')
        for b in fs['nodes'].values():
            require((b['nnodes'][:]==3).all(),'triangles required')
            ids[span(b)]=b['nodes'][:].reshape(-1,3)-1
        c0=unpack(fs['c0'],nf,0).astype('i4')-1;c1=unpack(fs['c1'],nf,0).astype('i4')-1
        use=(c0>=0)&live[c0]&((c1<0)|live[c1])&(ids[:,0]>=0)
        for i,t in zip(fs['zoneTopology/id'][:],fs['zoneTopology/zoneType'][:]):
            if t==31:use[fz[i]]=False
        wi=np.concatenate([np.arange(fz[k].start,fz[k].stop) for k in (35,38,39)])
        wall=xyz[ids[wi]]
        wa=.5*np.linalg.norm(np.cross(wall[:,1]-wall[:,0],wall[:,2]-wall[:,0]),axis=1)
        wz=np.concatenate([np.full(fz[k].stop-fz[k].start,k) for k in (35,38,39)])
        require(len(wi)==30484 and (wa>0).all() and use[wi].all(),'wall topology changed')
        wall_owner=ci[c0[wi]];z=z[active]
        require((z[wall_owner]!=125).all(),'expected fluid-side film patches')
        left=ci[c0[use]];right=np.where(c1[use]>=0,ci[c1[use]],-1)
        iv=tet_nodes(xyz,ids[use],left,right,n)
        ok=(right>=0)&(z[left]!=125)&(z[right]!=125)
        edges=np.asarray([left[ok],right[ok]])
        del ids,c0,c1,left,right
    centers=np.empty((n,3));vol=np.empty(n)
    for i in range(0,n,50000):
        s=slice(i,i+50000);t=xyz[iv[s]];centers[s]=t.mean(1)
        vol[s]=abs(np.linalg.det(t[:,1:]-t[:,:1]))/6
    require((vol>0).all() and abs(vol.sum()-2.4e-6)<1e-13,'volume mismatch')
    zz=xyz[iv,2]
    sel=np.flatnonzero((zz.min(1)<=0)&(zz.max(1)>=0))
    # Determine the actual containing tetrahedron for each pixel centre.
    t=xyz[iv[sel]]*1000
    inv=np.linalg.inv(t[:,1:]-t[:,:1])
    def cut(cx,cy,scale):
        raster=np.full((504,840),-1,'i4')
        x=(cx+scale*t[:,:,0]);y=(cy-scale*t[:,:,1])
        l=np.maximum(0,np.ceil(x.min(1)-1e-8).astype(int))
        h=np.minimum(839,np.floor(x.max(1)+1e-8).astype(int))
        b=np.maximum(0,np.ceil(y.min(1)-1e-8).astype(int))
        top=np.minimum(503,np.floor(y.max(1)+1e-8).astype(int))
        for j in np.flatnonzero((h>=l)&(top>=b)):
            yy,xx=np.mgrid[b[j]:top[j]+1,l[j]:h[j]+1]
            xx=xx.ravel();yy=yy.ravel()
            q=np.column_stack(((xx-cx)/scale,(cy-yy)/scale,np.zeros(len(xx))))
            B=(q-t[j,0])@inv[j]
            inside=(B.min(1)>=-1e-8)&(B.sum(1)<=1+1e-8)
            raster[yy[inside],xx[inside]]=sel[j]
        require((raster>=0).all(),'incomplete cross section')
        return raster
    raster=cut(420.,324.,150.)
    overview=cut(419.5,419.5,42.)
    return dict(zone=z,x_m=centers,volume=vol,wall_id=wi,wall_zone=wz,wall_xyz_m=wall.mean(1),area_m2=wa,
                raster=raster,overview=overview,active_id=active,parent_id=par,level=lev,edges=edges,wall_owner=wall_owner,cff_count=N)

def state(g,data):
    n=g['cff_count'];ids=g['active_id']
    with h5py.File(data) as f:
        res=f['results/1']
        def get(name):return unpack(res[name],n)[ids]
        t=get('phase-1/cells/SV_T')
        a=get('phase-3/cells/SV_VOF');b=get('phase-3/cells/SV_VOF_M1')
        a[g['zone']==125]=0;b[g['zone']==125]=0
        require(all(np.isfinite(x).all() for x in (a,b,t)),'nonfinite state')
        from records import walls
        return a,b,t,walls(f,g['wall_id'])
