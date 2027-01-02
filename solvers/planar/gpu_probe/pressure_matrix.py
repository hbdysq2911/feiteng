"""Construct a B6-style variable-density pressure graph on a planar CFF snapshot.
This reproduces the two-point coefficients in compatible.Mesh.weights on this
mesh. It does not recover Fluent's proprietary pressure correction matrix.
"""
import argparse
import gc
import hashlib
import json
from pathlib import Path
from time import perf_counter
import h5py
import numpy as np
import psutil


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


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


def make(case, data):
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
    with h5py.File(data,"r") as f:
        g=f["results/1"]
        def read(name):
            x = load_array(g[name],n,np.float64,start=nall-n,fill=np.nan)
            assert np.isfinite(x).all()
            return x
        a = read("phase-3/cells/SV_VOF")
        x = read("phase-1/cells/SV_P")
        assert a.min()>=0. and a.max()<=1.
        rho = (1.-a)*read("phase-2/cells/SV_DENSITY") + a*read("phase-3/cells/SV_DENSITY")
        assert (rho>0.).all()
    off=nall-n
    out=slice(*faces[40])
    assert (j[out]<0).all() and (i[out]>=off).all()
    di = np.abs(np.einsum("ij,ij->i",mid-ctr[i],normal))
    idx = np.flatnonzero((i>=off)&(j>=off))
    dj = np.abs(np.einsum("ij,ij->i",mid[idx]-ctr[j[idx]],normal[idx]))
    u, v = i[idx]-off, j[idx]-off
    assert np.all(di[idx]>0) and np.all(dj>0) and np.all(di[out]>0)
    w = length[idx]/(di[idx]*rho[u]+dj*rho[v])
    oi = i[out]-off
    out_weight = (length[out]/di[out])/rho[oi]
    del mid, normal, length, di, dj, ctr, idx, i, j, valid, rho, a
    # Match the B6 diagonal order (outlet contributions, then face order).
    diag=np.bincount(oi,weights=out_weight,minlength=n)
    np.add.at(diag,np.column_stack((u,v)).ravel(),np.repeat(w,2))
    assert np.all(diag>0.)
    dim=np.arange(n,dtype="i4")
    from scipy.sparse import csr_matrix
    A=csr_matrix((np.concatenate((diag,-w,-w)),
                  (np.concatenate((dim,u,v)),np.concatenate((dim,v,u)))),shape=(n,n))
    A.sort_indices()
    assert A.nnz==n+2*len(w) and np.max(np.diff(A.indptr))<=4
    assert np.isfinite(A.data).all()
    # Independent face-by-face discrete flux accumulation checks graph assembly.
    check=np.bincount(oi,weights=out_weight*x[oi],minlength=n)
    delta=w*(x[u]-x[v])
    check+=np.bincount(u,weights=delta,minlength=n)-np.bincount(v,weights=delta,minlength=n)
    err=float(np.max(abs(check-A@x)))
    assert err<1.e-10*max(1.,float(np.max(abs(check))))
    return A,x,err


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("case",type=Path)
    ap.add_argument("data",type=Path)
    ap.add_argument("output",type=Path)
    args=ap.parse_args()
    begin=perf_counter()
    A,x,err=make(args.case,args.data)
    elapsed=perf_counter()-begin
    gc.collect()
    with args.output.open("xb") as f:
        np.savez(f,rows=A.indptr,cols=A.indices,a=A.data,x=x)
    info=dict(flow_case_sha256=sha(args.case),flow_data_sha256=sha(args.data),
              output_sha256=sha(args.output),rows=A.shape[0],nnz=A.nnz,
              load_and_prepare_s=elapsed,flux_check_max_abs=err)
    m=psutil.Process().memory_info()
    info["host_peak_rss_MiB"]=getattr(m,"peak_wset",m.rss)/(1024**2)
    info["host_peak_commit_MiB"]=getattr(m,"peak_pagefile",m.vms)/(1024**2)
    args.output.with_suffix(".json").write_text(json.dumps(info,indent=2),encoding="utf-8")
    print(json.dumps(info),flush=True)
