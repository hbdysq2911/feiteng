"""Warm and cold FP64 SpMV probe. No pressure solve, pressure correction,
time advance or proprietary solver coupling. Reuses the planar gpu5 backend."""
import os
for k in ("MKL_NUM_THREADS","OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[k]="1"
import argparse
import hashlib
import json
from pathlib import Path
import statistics
import sys
from time import perf_counter
import numpy as np
import psutil
import scipy
from scipy.sparse import csr_matrix


def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()


def peak():
    m=psutil.Process().memory_info()
    return dict(host_peak_rss_MiB=getattr(m,"peak_wset",m.rss)/2**20,
                host_peak_commit_MiB=getattr(m,"peak_pagefile",m.vms)/2**20)


def timed(func,n=1):
    start=perf_counter()
    result=func()
    return (perf_counter()-start)*1000./n,result


def probe(args):
    sys.path.insert(0,str(args.planar_root.resolve()))
    from gpu5.cuda_csr import Cuda,CSRBatch
    from gpu5.ell import ELLBatch
    with np.load(args.matrix,allow_pickle=False) as f:
        x=f["x"];A=csr_matrix((f["a"],f["cols"],f["rows"]),shape=(len(x),len(x)))
    if x.dtype!=np.float64 or A.dtype!=np.float64:raise TypeError("FP64 expected")
    n=args.reps
    def cpu():
        return A@x
    def cpu_many():
        for _ in range(n):y=A@x
        return y
    cold_cpu,y=timed(cpu)
    if not np.isfinite(y).all():raise ValueError("Invalid result")
    obs={}
    def check(k,z):
        if z.shape!=y.shape or not np.isfinite(z).all():raise ValueError("bad output")
        err=np.abs(z-y)
        obs[k]=dict(max_abs=float(err.max()),neq=int(np.count_nonzero(err)),
                    unequal_bits=int(np.count_nonzero(z.view("u8")!=y.view("u8"))),
                    relative_l2=float(np.linalg.norm(err)/np.linalg.norm(y)))
        if obs[k]["relative_l2"]>1.e-13:raise ValueError("unacceptable FP64 error")
    context_ms,g=timed(Cuda)
    with g:
        batch_ms,batch=timed(lambda:dict(csr=CSRBatch,ell=ELLBatch)[args.format](g,A))
        with batch as h:
            a2=A.data[None,:];x2=x[None,:]
            def all_values():
                h.data(a2,x2);h.launch()
                return h.download()[0]
            def vector_io():
                h.put(h.x,x2);h.launch()
                return h.download()[0]
            def resident():
                h.launch();g.sync()
            def repeated():
                for _ in range(n):h.launch()
                g.sync()
            def reuse_n():
                h.data(a2,x2)
                for _ in range(n):h.launch()
                return h.download()[0]
            cold_ms,yfirst=timed(all_values)
            check("first",yfirst)
            cases=dict(cpu=(cpu,1),cpu_many=(cpu_many,n),
                       gpu_full=(all_values,1),gpu_vector=(vector_io,1),
                       gpu_sync=(resident,1),gpu_many=(repeated,n),gpu_reuse=(reuse_n,n))
            for k,(fn,count) in cases.items():
                z=fn()
                check(k,h.download()[0] if z is None else z)
            samples={k:[] for k in cases}
            keys=list(cases)
            for rep in range(args.rounds):
                j=rep%len(keys)
                ordered=keys[j:]+keys[:j]
                if rep%2:ordered.reverse()
                for k in ordered:
                    fn,count=cases[k]
                    t,z=timed(fn,count)
                    samples[k].append(t)
                    if z is not None and not np.array_equal(z,y):check(k,z)
            check("last",h.download()[0])
            stats={k:dict(median_ms=float(statistics.median(v)),
                          p10_ms=float(np.percentile(v,10)),p90_ms=float(np.percentile(v,90)))
                   for k,v in samples.items()}
            for k in stats:
                if k.startswith("gpu"):
                    ref="cpu_many" if k in ("gpu_many","gpu_reuse") else "cpu"
                    stats[k]["ratio_cpu_over_gpu"]=stats[ref]["median_ms"]/stats[k]["median_ms"]
            result=dict(matrix_sha256=sha(args.matrix),rows=len(x),nnz=A.nnz,layout=args.format,
                        numpy=np.__version__,scipy=scipy.__version__,python=sys.version.split()[0],
                        gpu=g.info,rounds=args.rounds,reps=n,context_ms=context_ms,upload_graph_ms=batch_ms,
                        initial_gpu_ms=cold_ms,first_gpu_total_ms=cold_ms+batch_ms+context_ms,
                        initial_cpu_ms=cold_cpu,gpu_buffers_MiB=g.peak/2**20,
                        samples=samples,timing=stats,accuracy=obs,
                        gpu_source={p.name:sha(p) for p in sorted((args.planar_root/"gpu5").glob("*.py"))},
                        **peak())
    with args.output.open("x",encoding="utf8") as f:json.dump(result,f,indent=2,allow_nan=False)
    print(args.format,result["gpu"],peak(),"init ms",round(result["first_gpu_total_ms"],2),
          "unequal bits",max(d["unequal_bits"] for d in obs.values()),
          {k:round(v["median_ms"],4) for k,v in stats.items()})


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("matrix",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--planar-root",type=Path,default=Path(__file__).resolve().parent.parent)
    p.add_argument("--format",choices=("csr","ell"),required=True)
    p.add_argument("--reps",type=int,default=20)
    p.add_argument("--rounds",type=int,default=15)
    parsed=p.parse_args()
    if min(parsed.reps,parsed.rounds)<1:p.error("positive repeat counts required")
    probe(parsed)
