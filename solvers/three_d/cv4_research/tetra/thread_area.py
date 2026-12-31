"""Single-process native-thread timing for the exact offline CV4 area sweep.
Use on Windows with one processor group. No Fluent calls. No field copies per worker.
"""
import os, time, datetime, threading, argparse, json, statistics, hashlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import ctypes as ct
import psutil
P=psutil.Process()
allowed=P.cpu_affinity()
import replay_area as ar
from replay_area import np,h5py,check,digest
K=ct.WinDLL('kernel32',use_last_error=True)
K.GetCurrentThread.restype=ct.c_void_p
K.SetThreadAffinityMask.argtypes=[ct.c_void_p,ct.c_size_t]
K.SetThreadAffinityMask.restype=ct.c_size_t

def pcores():
    length=ct.c_ulong()
    K.GetLogicalProcessorInformationEx(0,None,ct.byref(length))
    data=ct.create_string_buffer(length.value)
    check(K.GetLogicalProcessorInformationEx(0,data,ct.byref(length)), 'cpu topology')
    off=0
    cores=[]
    while off<length.value:
        size=ct.c_ulong.from_buffer(data,off+4).value
        check(size>=48 and ct.c_ushort.from_buffer(data,off+30).value==1,'requires one group')
        mask=ct.c_uint64.from_buffer(data,off+32).value
        ids=[i for i in allowed if mask&(1<<i)]
        if ids: cores.append((ct.c_ubyte.from_buffer(data,off+9).value,min(ids)))
        off+=size
    check(len(cores)>=8,'eight physical cores required')
    return [i for _,i in sorted(cores,key=lambda v:(-v[0],v[1]))[:8]],cores

def pin(i):
    check(K.SetThreadAffinityMask(K.GetCurrentThread(),1<<i)!=0,'affinity')
    check(K.GetCurrentProcessorNumber()==i,'worker cpu')

def busy():
    return any((p.info['name'] or '').lower() in ('fl_mpi2510.exe','fl_mpi2510')
               for p in psutil.process_iter(['name']))

def until_quiet(deadline):
    while busy():
        if time.monotonic()>deadline: raise TimeoutError('No Fluent-free gap')
        time.sleep(.25)

def signature(a):
    return hashlib.sha256(memoryview(a)).hexdigest()

def load(pairfile,src,build,archive):
    pair=json.loads(pairfile.read_bytes())
    ref=json.loads(archive.read_bytes())
    run=pairfile.parent.parent
    stem=run/pair['base']
    case,data=stem.with_suffix('.cas.h5'),stem.with_suffix('.dat.h5')
    grid=run/'grids/s158_3add3b48.npz'
    check(pair==ref['pair'] and pair['hash']==dict(case=digest(case),data=digest(data))
          and digest(grid)==ref['grid_sha256'],'input file mismatch')
    lib,meta=ar.build(src,build)
    check(meta['hash']==ref['hash'],'compiler, code or generated header differs')
    with h5py.File(data) as f:
        key=np.zeros(ar.N,np.int32)
        aov=np.full(ar.N,np.nan)
        for ds in f['results/1/phase-1/cells/SV_UDM_I'].values():
            sl=ar.sliceid(ds)
            if sl.start>=ar.FIRST:
                a,b=sl.start-ar.FIRST,sl.stop-ar.FIRST
                key[a:b]=ds[:,20]
                aov[a:b]=ds[:,65]
        alpha=f['results/1/phase-3/cells/SV_VOF_M1/1'][:]
        check(alpha.shape==(ar.N,) and np.isfinite(aov).all(),'stage8 fields')
    with h5py.File(case) as f:
        cells,nb,vol,err=ar.topology(lib,f['meshes/1'],key,grid)
    hosts=np.empty(ar.N,np.int32)
    ga=np.zeros(ar.N)
    m=lib.prepare(ar.N,cells,nb,alpha,ga,hosts)
    hosts=hosts[:m]
    check(m==5550 and np.array_equal(hosts,np.flatnonzero(aov>0)),'host list differs')
    for a in (hosts,cells,nb):a.flags.writeable=False
    meta.update(checkpoint=pair,grid_sha256=digest(grid),area_manifest_sha256=digest(archive),
                thread_script_sha256=digest(Path(__file__)),alpha_sha256=signature(alpha),
                host_sha256=signature(hosts),n=m,max_centroid_error_m=err)
    return lib,cells,nb,vol,hosts,aov,meta

def evaluate(pool,lib,cells,nb,blocks,cores,area,flags):
    # One contiguous, disjoint partition of the ascending active list per worker.
    # The barrier forces all workers to be live simultaneously. CDLL releases the GIL.
    bar=threading.Barrier(len(blocks),timeout=3.)
    def worker(cpu,block):
        pin(cpu)
        bar.wait()
        start=time.perf_counter()
        lib.sweep(len(block),block,cells,nb,area,flags)
        stop=time.perf_counter()
        return dict(logical=cpu,thread=threading.get_native_id(),hosts=len(block),duration=stop-start,
                    start=start,stop=stop)
    start=time.perf_counter()
    futures=[pool.submit(worker,c,b) for c,b in zip(cores,blocks)]
    workers=[f.result() for f in futures]
    elapsed=time.perf_counter()-start
    check(len(set(w['thread'] for w in workers))==len(blocks),'distinct workers')
    overlap=min(w['stop'] for w in workers)-max(w['start'] for w in workers)
    if len(blocks[0])>64: check(overlap>0,'no concurrent calls')
    for w in workers:
        w['start']-=start
        w['stop']-=start
    return dict(threads=len(blocks),elapsed_s=elapsed,simultaneous_s=overlap,workers=workers)

def main():
    ap=argparse.ArgumentParser()
    for arg in ('checkpoint','src','build','archive','output'): ap.add_argument(arg,type=Path)
    ap.add_argument('--timeout',type=float,default=420)
    args=ap.parse_args()
    cores,layout=pcores()
    lib,cells,nb,vol,hosts,ref,report=load(args.checkpoint,args.src,args.build,args.archive)
    print('Prepared. Waiting for Fluent-free window.',flush=True)
    proc_cpus=sorted(set(cores+[max(allowed)]))
    P.cpu_affinity(proc_cpus)
    pin(max(allowed))
    area=np.zeros(ar.N)
    flags=np.zeros((ar.N,5),np.int32)
    data=report['runs']=[]
    report.update(cpu_model=os.environ.get('PROCESSOR_IDENTIFIER'),cpu_topology=layout,
                  worker_cpus=cores,master=max(allowed),numpy=np.__version__,h5py=h5py.__version__,
                  priority=int(P.nice()),interrupted_samples=0)
    batches={t:np.array_split(hosts,t) for t in (1,2,4,8)}
    deadline=time.monotonic()+args.timeout
    with ThreadPoolExecutor(max_workers=8) as pool:
        until_quiet(deadline)
        # Common warm-up for all eight workers, excluded from reported times.
        evaluate(pool,lib,cells,nb,[b[:64] for b in batches[8]],cores,area,flags)
        expected=None
        # Rotate order to avoid giving one configuration all cold runs.
        for ix,order in enumerate(((1,2,4,8),(8,4,2,1),(4,1,8,2),(2,8,1,4))):
            for t in order:
                while True:
                    until_quiet(deadline)
                    area.fill(0.)
                    flags.fill(0)
                    started=datetime.datetime.now().isoformat(timespec='milliseconds')
                    r=evaluate(pool,lib,cells,nb,batches[t],cores,area,flags)
                    if not busy(): break
                    report['interrupted_samples']+=1
                if expected is None:
                    expected=(area.copy(),flags.copy())
                    err=np.linalg.norm((area-ref)*vol)/np.linalg.norm(ref*vol)
                    check(err<1.e-6 and np.array_equal(area>0,ref>0),'reference area mismatch')
                    report.update(area_rel_L2=float(err),integrated_m2=float(area@vol),
                                  area_sha256=signature(area),flags_sha256=signature(flags),
                                  failure_counts=flags[:,2:].sum(axis=0).tolist())
                equal=np.array_equal(area.view(np.uint64),expected[0].view(np.uint64))
                check(equal and np.array_equal(flags,expected[1]),'bitwise mismatch')
                r.update(round=ix+1,started=started,bitwise_equal=True)
                data.append(r)
    times={t:[v['elapsed_s'] for v in data if v['threads']==t] for t in batches}
    med={t:statistics.median(v) for t,v in times.items()}
    report['summary']=[dict(threads=t,median_s=med[t],speedup=med[1]/med[t],
        minimum_s=min(times[t]),maximum_s=max(times[t]),parallel_efficiency=med[1]/med[t]/t)
        for t in batches]
    report['peak_working_set_bytes']=P.memory_info().peak_wset
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf8')
    print(report['summary'],report['peak_working_set_bytes'],flush=True)

if __name__=='__main__':main()
