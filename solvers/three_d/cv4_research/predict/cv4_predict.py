"""Offline CV4 coarse-predictor screen. This program never starts Fluent or updates its fields."""
import os
for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[name]="1"
import argparse, csv, hashlib, json, time, sys, platform
from pathlib import Path
if os.name=="nt":
    import ctypes
    k=ctypes.WinDLL("kernel32",use_last_error=True)
    k.GetCurrentProcess.restype=ctypes.c_void_p
    k.SetPriorityClass.argtypes=[ctypes.c_void_p,ctypes.c_ulong]
    if not k.SetPriorityClass(k.GetCurrentProcess(),0x4000):
        raise OSError(ctypes.get_last_error(),"Failed to set BelowNormal priority")
import numpy as np

HORIZONS=(1,4,8,16)
DT=1.5e-7
SEED=184
LAGS=3
RANK=4
CHANNELS=("vapor_m3","evap","pabs_min_Pa","pmax_Pa","Tw35_K","Tw38_K","Tw39_K","active_faces","film_evap_cum_kg","pit_outside_m3")
ZERO=("active_faces","film_evap_cum_kg","pit_outside_m3")
METHODS=("hold","secant","ridge","MLP")

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def write_csv(path,rows):
    with path.open("w",encoding="utf-8-sig",newline="") as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def segment(path,lo,hi):
    with path.open(encoding="utf-8-sig",newline="") as fp:
        rows=[r for r in csv.DictReader(fp) if lo<=int(r['step'])<=hi]
    if [int(r["step"]) for r in rows]!=list(range(lo,hi+1)):
        raise ValueError("Missing/duplicate/reordered steps")
    t=np.array([float(r["time_s"]) for r in rows])
    dt=np.array([float(r["dt_s"]) for r in rows])
    if np.max(np.abs(dt-DT))>1e-15 or np.max(np.abs(np.diff(t)-DT))>1e-13:
        raise ValueError("Use native equally spaced CV4 segment")
    if max(abs(u-.1-float(r['age_ms'])*.001) for u,r in zip(t,rows))>1e-13:
        raise ValueError("Age/clock mismatch")
    return rows,t

def read_wall(d,rows,manifest):
    meshes={}
    T=[]
    for r in rows:
        n=int(r["step"])
        s=r["grid"]
        if s not in meshes:
            g=d/"grids"/(s+".npz")
            manifest["grids/"+g.name]=digest(g)
            with np.load(g,allow_pickle=False) as f:
                meshes[s]={k:f[k] for k in ("wall_id","area_m2","wall_zone","wall_xyz_m")}
            if len(meshes)>1:
                ref=next(iter(meshes.values()))
                if not all(np.array_equal(v,ref[k]) for k,v in meshes[s].items()):
                    raise ValueError("Grid changes across sessions")
        g=meshes[s]
        path=d/"wall"/f"{n:08d}.npz"
        manifest["wall/"+path.name]=digest(path)
        with np.load(path,allow_pickle=False) as f:
            ud=f['udm20_48']
            if int(f["step"])!=n or abs(float(f["time_s"])-float(r["time_s"]))>1e-12 or str(f["grid"])!=s:
                raise ValueError("Wall file mismatch")
        if ud.shape!=(29,30484) or not np.isfinite(ud).all() or not np.all(ud[11]==73224) or not np.all(ud[-1]==n):
            raise ValueError("Bad CV4 face history")
        if np.max(abs(ud[4]-float(r['time_s'])))>1e-12:
            raise ValueError("Face time mismatch")
        for z in (35,38,39):
            ix=g["wall_zone"]==z
            if abs(np.average(ud[16,ix],weights=g["area_m2"][ix])-float(r[f"Tw{z}_K"]))>1e-10:
                raise ValueError("UDM36 zone readback mismatch")
        T.append(ud[16].copy())
    return np.array(T),g

def fit(training,weights=None):
    # All transforms, active channels, POD directions and learned parameters use only training.
    t0=time.perf_counter()
    diff=np.diff(training,axis=0)
    if weights is None:
        active=np.flatnonzero(np.std(diff,axis=0)>0)
        P=np.eye(diff.shape[1])[:,active]
        Q=P.T
        pod=None
        F=diff[:,active]
    else:
        sw=np.sqrt(weights/weights.sum())
        A=diff*sw
        # Time snapshots avoid a dense face-by-face covariance matrix.
        eig,U=np.linalg.eigh(A@A.T)
        if eig[-RANK]<=0: raise ValueError("insufficient rank")
        V=(A.T@U[:,-RANK:])/np.sqrt(eig[-RANK:])
        P=V*sw[:,None]; Q=V.T/sw
        F=diff@P
        pod=float(eig[-RANK:].sum()/eig.sum())
    mean=F.mean(0); std=F.std(0)
    if np.any(std==0): raise ValueError("constant projected derivative")
    D=(F-mean)/std
    X=np.stack([D[i-LAGS:i].ravel() for i in range(LAGS,len(D))])
    y=D[LAGS:]
    t1=time.perf_counter()
    B=np.linalg.solve(X.T@X+np.eye(X.shape[1])*0.1,X.T@y)
    t2=time.perf_counter()
    rng=np.random.default_rng(SEED)
    hidden=8
    W=[rng.normal(size=(X.shape[1],hidden))/np.sqrt(X.shape[1]),np.zeros(hidden),
       rng.normal(size=(hidden,y.shape[1]))/np.sqrt(hidden),np.zeros(y.shape[1])]
    mom=[np.zeros_like(a) for a in W]; var=[np.zeros_like(a) for a in W]
    for it in range(1,351):
        Z=np.tanh(X@W[0]+W[1])
        r=(Z@W[2]+W[3]-y)/len(X)
        dZ=(r@W[2].T)*(1.-Z*Z)
        for j,g in enumerate((X.T@dZ,dZ.sum(0),Z.T@r,r.sum(0))):
            g=g+1e-3*W[j]
            mom[j]=.9*mom[j]+.1*g
            var[j]=.999*var[j]+.001*g*g
            W[j]-=.01*(mom[j]/(1-.9**it))/(np.sqrt(var[j]/(1-.999**it))+1e-8)
    t3=time.perf_counter()
    info=dict(train_snapshots=len(training),train_pairs=len(X),hidden=hidden,
              parameters=sum(a.size for a in W),feature_ms=1e3*(t1-t0),ridge_ms=1e3*(t2-t1),MLP_ms=1e3*(t3-t2),
              pod_train_energy_fraction=pod)
    return (P,Q,mean,std,B,W),info

def forecast(model,history,h,method):
    # No access to intermediate observed values inside a slice.
    if len(history)!=LAGS+1: raise ValueError("history")
    if method=="hold": return history[-1].copy()
    if method=="secant": return history[-1]+h*(history[-1]-history[-2])
    P,Q,mean,std,B,W=model
    d=(np.diff(history,axis=0)@P-mean)/std
    total=np.zeros_like(mean)
    for _ in range(h):
        x=d.ravel()
        y=x@B if method=="ridge" else np.tanh(x@W[0]+W[1])@W[2]+W[3]
        total+=mean+std*y
        d[:-1]=d[1:]; d[-1]=y
    return history[-1]+total@Q

def latency(model,hist,h,method,n):
    forecast(model,hist,h,method)
    costs=[]
    for _ in range(7):
        before=time.perf_counter_ns()
        for _ in range(n): forecast(model,hist,h,method)
        costs.append((time.perf_counter_ns()-before)/(n*1e3))
    return float(np.median(costs))

def evaluate(data,t,first,train_end,model,labels,grid=None):
    cut=train_end-first
    detail=[]; metrics=[]
    for h in HORIZONS:
        origins=np.arange(cut,len(data)-h)
        if (origins+h<=cut).any(): raise ValueError("train/test overlap")
        if np.max(abs(t[origins+h]-t[origins]-h*DT))>1e-12: raise ValueError("horizon drift")
        truth=data[origins+h]; start=data[origins]
        for method in METHODS:
            usec=latency(model,data[cut-LAGS:cut+1],h,method,4 if grid is not None else 40)
            pred=np.stack([forecast(model,data[i-LAGS:i+1],h,method) for i in origins])
            if not np.isfinite(pred).all(): raise ValueError("forecast divergence")
            err=pred-truth
            rec=dict(method=method,steps=h,horizon_us=round(h*DT*1e6,6),windows=len(origins),inference_us=usec)
            if grid is None:
                for j,key in enumerate(labels):
                    rec[key+"_mae"]=float(abs(err[:,j]).mean())
                    rec[key+"_max_abs"]=float(abs(err[:,j]).max())
                    if key=="vapor_m3":
                        rec["volume_increment_error_l1_pct"]=float(abs(err[:,j]).sum()/abs(truth[:,j]-start[:,j]).sum()*100)
                    if key=="active_faces":
                        crosses=(start[:,j]==0)&(truth[:,j]>0)
                        rec["pre_onset_windows_crossing"]=int(crosses.sum())
                        rec["crossings_missed"]=int(np.sum(crosses&(pred[:,j]==0)))
                for k,o in enumerate(origins):
                    row=dict(method=method,h=h,origin_step=int(o+first),end_step=int(o+first+h),
                             t_origin_s=t[o],t_end_s=t[o+h])
                    for j,name in enumerate(labels):
                        row[name+"_pred"]=pred[k,j];row[name+"_actual"]=truth[k,j]
                    detail.append(row)
            else:
                weights=grid["area_m2"]/grid["area_m2"].sum()
                mse=err**2@weights
                growth=(truth-start)**2@weights
                rec["weighted_rmse_K"]=float(np.sqrt(mse.mean()))
                rec["rmse_fraction_of_increment"]=float(np.sqrt(mse.sum()/growth.sum()))
                rec["max_face_error_K"]=float(abs(err).max())
                worst=np.zeros(len(origins))
                for z in (35,38,39):
                    ix=grid['wall_zone']==z
                    bias=err[:,ix]@(weights[ix]/weights[ix].sum())
                    worst=np.maximum(worst,abs(bias))
                    rec[f"Tw{z}_max_zone_error_K"]=float(abs(bias).max())
                for k,o in enumerate(origins):
                    detail.append(dict(method=method,h=h,origin_step=int(o+first),end_step=int(o+first+h),
                                       t_origin_s=t[o],t_end_s=t[o+h],rmse_K=np.sqrt(mse[k]),
                                       worst_zone_K=worst[k],max_face_K=abs(err[k]).max()))
            metrics.append(rec)
    return metrics,detail
def source_integral(rows,train_end=189,first=126):
    """Reduced constant-density, negligible outlet approximation. No onsets are inferred."""
    rho=np.array([float(r['vapor_mass'])/float(r['vapor_m3']) for r in rows])
    q=np.array([float(r['evap'])-float(r['cond'])+float(r['film']) for r in rows])
    V=np.array([float(r['vapor_m3']) for r in rows])
    t=np.array([float(r['time_s']) for r in rows])
    cut=train_end-first
    learner,info=fit(q[:cut+1,None].copy())
    result=[];details=[]
    def pred(x,r,v,h,method):
        # Volume increments use future net source estimates, never measured future source.
        if method=='source_linear':
            inc=h*x[-1]+(h*(h+1)/2)*(x[-1]-x[-2])
            return v+DT*inc/r
        _,_,mean,std,B,W=learner
        d=(np.diff(x)[:,None]-mean)/std
        qp=x[-1];integral=0.
        for _ in range(h):
            y=d.ravel()@B if method=="source_ridge" else np.tanh(d.ravel()@W[0]+W[1])@W[2]+W[3]
            qp+=mean[0]+std[0]*y[0]
            integral+=qp
            d[:-1]=d[1:];d[-1]=y
        return v+DT*integral/r
    for h in HORIZONS:
        orig=np.arange(cut,len(rows)-h)
        for method in ('source_linear','source_ridge','source_MLP'):
            us=[]
            for _ in range(7):
                tic=time.perf_counter_ns()
                predv=[pred(q[o-LAGS:o+1],rho[o],V[o],h,method) for o in orig]
                us.append((time.perf_counter_ns()-tic)/(1e3*len(orig)))
            err=np.abs(np.array(predv)-V[orig+h])
            actual_growth=V[orig+h]-V[orig]
            result.append(dict(method=method,h=h,windows=len(orig),horizon_us=round(h*DT*1e6,6),
                               increment_l1_pct=100*err.sum()/abs(actual_growth).sum(),
                               volume_mae_m3=err.mean(),volume_max_abs_m3=err.max(),inference_us=float(np.median(us))))
            for j,o in enumerate(orig):
                details.append(dict(method=method,h=h,origin_step=int(o+first),end_step=int(o+h+first),
                                    t_origin_s=t[o],t_end_s=t[o+h],origin_density_kg_m3=rho[o],
                                    pred_vapor_m3=predv[j],actual_vapor_m3=V[o+h]))
    info["min_rho_kg_m3"]=float(rho.min());info["max_rho_kg_m3"]=float(rho.max())
    info["max_abs_balance_difference_m3"]=float(abs(np.diff(V)-q[1:]*DT/rho[:-1]).max())
    return result,details,info


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--server",type=Path,required=True)
    ap.add_argument("--local",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    o=args.out
    o.mkdir(exist_ok=True,parents=True)
    manifest=dict(script=digest(Path(__file__)),server=digest(args.server),local=digest(args.local/"monitor.csv"))
    rows,t=segment(args.server,126,223)
    y=np.array([[float(r[k]) for k in CHANNELS] for r in rows])
    if not np.isfinite(y).all(): raise ValueError("Missing server channel")
    for k in ZERO:
        if np.any(y[:64,CHANNELS.index(k)]!=0): raise ValueError("Revisit zero-channel model")
    # Trigger lazy BLAS initialization prior to fitting and timing all variants.
    np.linalg.solve(np.eye(3),np.ones(3))
    np.linalg.eigh(np.eye(3))
    np.ones((4,4))@np.ones((4,4))
    sr,sd,si=source_integral(rows)
    write_csv(o/"source_metrics.csv",sr)
    write_csv(o/"source_forecasts.csv",sd)
    print("source_volume",si)
    for r in sr:
        print("h=%2d %-13s MAE/advance %7.4f%%  latency %7.2f us"%(r["h"],r["method"],r["increment_l1_pct"],r["inference_us"]))
    mod,sm=fit(y[:64].copy())
    ms,ds=evaluate(y,t,126,189,mod,CHANNELS)
    wr,wt=segment(args.local/"monitor.csv",135,200)
    # This is a within-machine split. Never train on a different machine's future timeline.
    lr,ld,li=source_integral(wr,174,135)
    write_csv(o/"local_source_metrics.csv",lr)
    write_csv(o/"local_source_forecasts.csv",ld)
    w,g=read_wall(args.local,wr,manifest)
    wm,wi=fit(w[:40].copy(),g["area_m2"])
    mw,dw=evaluate(w,wt,135,174,wm,None,g)
    info=dict(python=sys.version,machine=platform.machine(),numpy=np.__version__,thread_limit=1,seed=SEED,
              scalar=sm,wall=wi,source=si,local_source=li,wall_faces=len(g["wall_id"]),inputs=manifest,
              first_film=next(int(r["step"]) for r in rows if float(r["active_faces"])>0),
              first_evap=next(int(r["step"]) for r in rows if float(r["film_evap_cum_kg"])>0),
              vapor_outside_max_m3=max(float(r["pit_outside_m3"]) for r in rows),
              train_scalar_us=list((t[[0,63]]-.1)*1e6),test_end_scalar_us=float((t[-1]-.1)*1e6),
              train_wall_us=list((wt[[0,39]]-.1)*1e6),test_end_wall_us=float((wt[-1]-.1)*1e6))
    (o/"provenance.json").write_text(json.dumps(info,ensure_ascii=False,indent=2,allow_nan=False),encoding="utf-8")
    for name,seq in (("server_metrics",ms),("server_forecasts",ds),("wall_metrics",mw),("wall_forecasts",dw)):
        write_csv(o/(name+".csv"),seq)
    print("training",sm,wi,"first wet sweep/evap",info["first_film"],info["first_evap"])
    print("h method n usec |vol. growth, pressure MAE, pressure max, misses/total| wall usec rmse_K, increment relative, max face")
    for a,b in zip(ms,mw):
        print("%2d %-6s %2d %.1f | %.2f%% %.0f %.0f %d/%d | %.1f %.4g %.3f %.3g"%(a["steps"],a["method"],a["windows"],
          a["inference_us"],a["volume_increment_error_l1_pct"],a["pabs_min_Pa_mae"],a["pabs_min_Pa_max_abs"],a["crossings_missed"],
          a["pre_onset_windows_crossing"],b["inference_us"],b["weighted_rmse_K"],b["rmse_fraction_of_increment"],b["max_face_error_K"]))
if __name__=="__main__":
    main()


