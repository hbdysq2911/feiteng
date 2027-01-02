"""One-thread CPU benchmark, equivalent to moving.py's pool grouping and flux sum."""
from moving import np, Path, time, headroom, EXPAND, sys, argparse, json, csv, psutil, gc
import moving as ref
import os
os.environ['NUMBA_NUM_THREADS']='1'
from numba import njit
import numba

@njit(fastmath=False)
def protect(a, x,y,box,adj,bounds, keep,band,visited,q,w):
    """Face-connected components and a bounded prospective guard. No next-frame reads."""
    n=len(a);count=0;ngap=0;tail=0
    left=low=np.inf;right=high=-np.inf
    visited[:]=False
    for j in range(n):
        hot=a[j]>0
        band[j]=hot
        if hot:
            q[tail]=j;tail+=1
            left=min(left,box[j,0]);right=max(right,box[j,1])
            low=min(low,box[j,2]);high=max(high,box[j,3])
    if tail==0:
        keep[:]=False
        return 0,0
    part=np.empty((2,5),np.float64)
    for idx in range(tail):
        j=q[idx]
        if a[j]<.5 or visited[j]: continue
        # Count each connected component. Only two are needed for the bridge audit.
        visited[j]=True;w[0]=j;head=0;stop=1
        xmin=xmax=x[j];ymin=ymax=y[j];sx=0.
        while head<stop:
            u=w[head];head+=1
            xmin=min(xmin,x[u]);xmax=max(xmax,x[u])
            ymin=min(ymin,y[u]);ymax=max(ymax,y[u]);sx+=x[u]
            for z in range(3):
                v=adj[u,z]
                if a[v]>=.5 and not visited[v]:
                    w[stop]=v;stop+=1;visited[v]=True
        if count<2:
            part[count,0]=sx/stop
            part[count,1]=xmin;part[count,2]=xmax
            part[count,3]=ymin;part[count,4]=ymax
        count+=1
    head=0
    for layer in range(4):
        stop=tail
        while head<stop:
            u=q[head];head+=1
            for z in range(3):
                v=adj[u,z]
                if not band[v]:
                    q[tail]=v;tail+=1;band[v]=True
    left-=bounds[0];right+=bounds[0];low-=bounds[1];high+=bounds[2]
    for j in range(n):
        # Eager booleans enable SIMD without relaxing floating-point semantics.
        keep[j]=band[j]|((box[j,1]>=left)&(box[j,0]<=right)&(box[j,3]>=low)&(box[j,2]<=high))
    if count==2:
        l=0 if part[0,0]<part[1,0] else 1
        xmin=part[l,2];xmax=part[1-l,1]
        ymin=max(part[0,3],part[1,3]);ymax=min(part[0,4],part[1,4])
        for j in range(n):
            if xmin<x[j]<xmax and ymin<y[j]<ymax and a[j]<.5:
                if not keep[j]: raise ValueError('unprotected bridge')
                ngap+=1
    return count,ngap

@njit(fastmath=False)
def pack(star,base,keep,lock,V,a,t,groups,idx,cold,area,av,tv):
    # Parent ordering, child ordering, reduction order match the full reference map.
    groups[:]=0
    for j in range(len(star)):
        if keep[j] and star[j]>=0:groups[star[j]]=-1
    k=0
    for z in range(len(groups)):
        if groups[z]>=0:
            groups[z]=k;area[k]=base[z];av[k]=0.;tv[k]=0.;k+=1
    nc=k
    for j in range(len(a)):
        s=star[j];dst=-1 if s<0 else groups[s]
        cold[j]=dst>=0
        if dst<0:
            idx[j]=k;area[k]=V[j];av[k]=a[j];tv[k]=t[j];k+=1
        else:
            if a[j]!=0. or lock[j]:raise ValueError('protected child')
            idx[j]=dst;tv[dst]+=V[j]*t[j]
    for z in range(nc):tv[z]/=area[z]
    return k

@njit(fastmath=False)
def subfaces(i,j,flux,idx,p,q,f):
    tail=0
    for z in range(len(i)):
        u=idx[i[z]];v=idx[j[z]]
        if u!=v:
            p[tail]=u;q[tail]=v;f[tail]=flux[z];tail+=1
    return tail

@njit(fastmath=False)
def fv(p,q,f,n,nf,d,b):
    # Preserve owner/neighbor accumulation order and final subtraction in np.bincount.
    d[:n]=0.;b[:n]=0.
    for z in range(nf):
        d[p[z]]+=f[z]
        b[q[z]]+=f[z]
    for j in range(n):d[j]-=b[j]

def setup(m):
    x,y,r=m['x'],m['y'],m['r']
    n=len(x);adj=m['near']
    box=np.column_stack((x-r,x+r,y-r,y+r))
    z=m['star'];valid=z>=0
    # Original star IDs are order-compressed without changing grouping.
    stars=np.full(len(z),-1,'i4')
    stars[valid]=np.unique(z[valid],return_inverse=True)[1]
    base=np.bincount(stars[valid],m['V'][valid])
    e=lambda dtype:np.empty(n,dtype)
    keep,band,visited=[e(bool) for _ in range(3)]
    idx=e('i4');cold=e(bool)
    area,av,tv,d,b=[e(float) for _ in range(5)]
    groups=np.empty(len(base),'i4')
    i,j,f=m['i'],m['j'],m['flux']
    p,q,g=[np.empty_like(t) for t in [i,j,f]]
    return dict(gate=(x,y,box,adj,EXPAND,keep,band,visited,e('i4'),e('i4')),
                stars=(stars,base,keep,m['lock'],m['V']),buf=(groups,idx,cold,area,av,tv),
                faces=(i,j,f,idx,p,q,g),fine=(i,j,f,n,len(i),d,b),db=(d,b),band=band,keep=keep)

def run(w,a,t,method,loops):
    tick=time.perf_counter
    start=tick()
    if method=='moving':
        branch,gap=protect(a,*w['gate'])
        mark=tick()
        n=pack(*w['stars'],a,t,*w['buf'])
        project=tick()
        nf=subfaces(*w['faces'])
        args=(*w['faces'][-3:],n,nf,*w['db'])
    else:
        project=mark=start
        args=w['fine'];n=args[3];nf=args[4];branch=gap=0
    core=tick()
    for _ in range(loops):
        fv(*args)
    end=tick()
    return dict(total=end-start,mark=mark-start,project_map=project-mark,subfaces=core-project,
                ops=end-core,cells_pool=n,edges=nf,branches=branch,gap=gap)

def audit(w,m,synthetic):
    previous=None;out=[]
    for k,(name,a,T,h) in enumerate(synthetic):
        z=run(w,a,T,'moving',1)
        keep,b,g,band=ref.marker(a,m)
        assert b==z['branches'] and g==z['gap']
        assert np.array_equal(keep,w['keep']) and np.array_equal(band,w['band'])
        top,_=ref.topology(keep,m,None)
        idx,cold,V,p,q,f=top;av,tv=ref.project(top,m,a,T)
        n=z['cells_pool'];nf=z['edges']
        assert n==len(V) and nf==len(p)
        cmp=[(idx,w['buf'][1]),(cold,w['buf'][2]),(V,w['buf'][3][:n]),(av,w['buf'][4][:n]),
             (tv,w['buf'][5][:n]),(p,w['faces'][-3][:nf]),(q,w['faces'][-2][:nf]),(f,w['faces'][-1][:nf]),
             (ref.divergence(p,q,f,n),w['db'][0][:n])]
        for j,(wanted,actual) in enumerate(cmp):
            assert np.array_equal(wanted,actual),(name,j,float(np.max(abs(wanted-actual))))
        nxt=synthetic[k+1][1] if k+1<len(synthetic) else None
        row=ref.examine(a,T,h,top,band,m,previous,nxt)
        row.update(frame=name,exact_vs_numpy=True,branches=b,gap_cells=g)
        previous=cold;out.append(row)
        run(w,a,T,'fine',1)
        assert np.array_equal(w['db'][0],ref.divergence(m['i'],m['j'],m['flux'],len(m['V'])))
    assert [x['branches'] for x in out]==[2,2,2,1,1,1,1,1]
    assert out[2]['gap_cells']>0 and sum(x['refined'] for x in out)>0
    assert sum(x['coarsened'] for x in out[1:])>0
    return out

def bench(w,series,loops,trials):
    methods=('fine','moving')
    samples={k:[] for k in methods}
    for z in range(trials):
        headroom()
        for k,(name,a,T,h) in enumerate(series):
            for order in range(2):
                method=methods[(k+z+order)%2]
                sample=run(w,a,T,method,loops)
                samples[method].append(sample)
    summary={};rows=[dict(frame=item[0]) for item in series]
    for method,data in samples.items():
        runs={key:np.array([x[key] for x in data]).reshape(trials,len(series)) for key in data[0]}
        summary[method]={key:float(np.median(t.sum(axis=1))) for key,t in runs.items()}
        summary[method]['trials_s']=runs['total'].sum(axis=1).tolist()
        for k,row in enumerate(rows):
            row.update({method+'_'+key:float(np.median(t[:,k])) for key,t in runs.items()})
    for row in rows:
        row['gross_ratio']=row['fine_total']/row['moving_total']
        row['op_ratio']=row['fine_ops']/row['moving_ops']
    for what,key in [('total','gross_ratio'),('ops','op_ratio')]:
        summary[key]=summary['fine'][what]/summary['moving'][what]
    summary['pair_ratios']=(np.array(summary['fine']['trials_s'])/np.array(summary['moving']['trials_s'])).tolist()
    return dict(summary=summary,frames=rows,trials=samples)

def main():
    p=argparse.ArgumentParser()
    for arg in ('prefix','parent_dir','far_path','out'):p.add_argument(arg,type=Path)
    p.add_argument('--loops',type=int,nargs='+',default=[16,64])
    p.add_argument('--trials',type=int,default=5)
    opts=p.parse_args()
    assert min(opts.loops)>0 and opts.trials>0
    headroom()
    m=ref.load(opts)
    import far
    real,walls=ref.real_frames(opts,m)
    series=ref.make_test(opts,m,real)
    st=time.perf_counter();w=setup(m)
    setup_s=time.perf_counter()-st
    st=time.perf_counter()
    for method in ('moving','fine'):run(w,series[0][1],series[0][2],method,1)
    warm_s=time.perf_counter()-st
    print('setup warm',setup_s,warm_s,flush=True)
    checks=audit(w,m,series)
    print('audit OK',flush=True)
    data=dict(setup_s=setup_s,compile_warm_s=warm_s,checks=checks,walls=walls,
              backend=dict(numba=numba.__version__,numpy=np.__version__,python=sys.version.split()[0]),
              grid=m['checks'],trials=opts.trials,loops=opts.loops,
              hashes={p.name:far.digest(p) for p in (Path(__file__),Path(ref.__file__),Path(__file__).with_name('frames.py'),
                                                 opts.far_path/'far.py',opts.out/'frames.npz',opts.parent_dir/'parents.npz')})
    for count in opts.loops:
        gc.collect()
        report=bench(w,series,count,opts.trials)
        data[str(count)]=report
        print(count,report['summary'],flush=True)
        with (opts.out/f'fused_{count}.csv').open('w',encoding='utf-8-sig',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(report['frames'][0]))
            writer.writeheader();writer.writerows(report['frames'])
    mem=psutil.Process().memory_info()
    data['peak_commit_mb']=getattr(mem,'peak_pagefile',mem.vms)/1e6
    (opts.out/'fused.json').write_text(json.dumps(data,indent=2,allow_nan=False),encoding='utf8')
if __name__=='__main__':main()
