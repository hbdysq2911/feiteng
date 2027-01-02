"""Remake the stage-12 pressure stencil on externally supplied synthetic fractions."""
import numpy as np
import h5py
from scipy.sparse import csr_matrix

def topology(group):
    z = group["zoneTopology"]
    return {int(k): (int(x)-1, int(y)) for k,x,y in zip(z["id"][:],z["minId"][:],z["maxId"][:])}


def load_array(group, n, dtype, *, start=0, fill=0):
    a = np.full(n,fill,dtype=dtype)
    for item in group.values():
        lo,hi = int(item.attrs["minId"][0])-1-start, int(item.attrs["maxId"][0])-start
        assert 0 <= lo < hi <= n
        a[lo:hi] = item[:]
    return a


def geometry(case):
    with h5py.File(case,"r") as f:
        m = f["meshes/1"]
        assert "tree" not in m["cells"]
        cells, faces = topology(m["cells"]),topology(m["faces"])
        assert set(cells)=={125,152,179,206} and cells[125][0]==0 and 40 in faces
        nall = max(hi for lo,hi in cells.values())
        n = nall-cells[125][1]
        nf = max(hi for lo,hi in faces.values())
        xyz = m["nodes/coords/1"][:]
        assert xyz.shape[1]==2 and len(m["nodes/coords"])==1
        fg = m["faces/nodes/1"]
        assert len(m["faces/nodes"])==1 and (fg["nnodes"][:]==2).all()
        ids = fg["nodes"][:].reshape((nf,2)).astype("i4")-1
        i = load_array(m["faces/c0"],nf,"i4")-1
        j = load_array(m["faces/c1"],nf,"i4")-1
    valid = j>=0
    assert i.min()>=0 and i.max()<nall and j.max()<nall
    assert np.all(np.bincount(i,minlength=nall)+np.bincount(j[valid],minlength=nall)==3)
    mid = .5*(xyz[ids[:,0]] + xyz[ids[:,1]])
    edge = xyz[ids[:,1]] - xyz[ids[:,0]]
    del ids, xyz
    length = np.hypot(edge[:,0],edge[:,1])
    assert (length>0).all()
    normal = edge[:,::-1]/length[:,None]
    normal[:,1] *= -1.
    del edge
    # Triangle centroid equals the mean of its three edge midpoints.
    ctr = np.empty((nall,2))
    for k in (0,1):
        ctr[:,k] = (np.bincount(i,weights=mid[:,k],minlength=nall) +
                    np.bincount(j[valid],weights=mid[valid,k],minlength=nall))/3.
    off=nall-n
    out=slice(*faces[40])
    assert (j[out]<0).all() and (i[out]>=off).all()
    di = np.abs(np.einsum("ij,ij->i",mid-ctr[i],normal))
    idx = np.flatnonzero((i>=off)&(j>=off))
    dj = np.abs(np.einsum("ij,ij->i",mid[idx]-ctr[j[idx]],normal[idx]))
    u, v = i[idx]-off, j[idx]-off
    assert np.all(di[idx]>0) and np.all(dj>0) and np.all(di[out]>0)
    oi=i[out]-off
    return (n,u,v,length[idx],di[idx],dj,oi,length[out]/di[out])

def phase_values(data,n):
    with h5py.File(data,"r") as f:
        g=f["results/1"]
        def read(name):
            node=g[name]
            off=min(int(obj.attrs["minId"][0]) for obj in node.values())-1
            x=load_array(node,n,np.float64,start=off,fill=np.nan)
            assert np.isfinite(x).all()
            return x
        return (read("phase-3/cells/SV_VOF"),read("phase-2/cells/SV_DENSITY"),read("phase-3/cells/SV_DENSITY"))

def assemble(geom,alpha,rl,rv):
    n,u,v,L,di,dj,oi,out=geom
    assert len(alpha)==n and alpha.min()>=0 and alpha.max()<=1
    rho=(1.-alpha)*rl+alpha*rv
    w=L/(di*rho[u]+dj*rho[v])
    diag=np.bincount(oi,weights=out/rho[oi],minlength=n)
    np.add.at(diag,np.column_stack((u,v)).ravel(),np.repeat(w,2))
    axis=np.arange(n,dtype="i4")
    A=csr_matrix((np.concatenate((diag,-w,-w)),
                 (np.concatenate((axis,u,v)),np.concatenate((axis,v,u)))),shape=(n,n))
    A.sort_indices()
    assert A.nnz==n+2*len(u)
    return A
