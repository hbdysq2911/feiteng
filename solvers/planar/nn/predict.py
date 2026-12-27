"""Fixed-lag neural extrapolator for one smooth, film-free, unremeshed time window.
The training prefix predates every test label. Neither a CFD source nor a state filter.
Uses one shared per-degree-of-freedom MLP for each field group; NumPy only.
"""
import numpy as np

GROUPS=('a','T','U','q','out','af')

def design(obs,name):
    """Recent slope and slope changes. Feature scaling depends only on the past."""
    x=[getattr(a,name).ravel() for a in obs[-5:]]
    dif=[x[j+1]-x[j] for j in range(4)]
    mag=np.maximum.reduce([np.abs(d) for d in dif])
    idx=np.flatnonzero(mag>max(mag.max(initial=0.)*1e-9,1e-30))
    m=mag[idx]
    u,v,w,y=[d[idx]/m for d in dif]
    inp=np.column_stack((y,20*(y-w),20*(w-v),20*(v-u),60*(y-2*w+v)))
    # Compress only the regression features. No change to any governing equation.
    return idx, m, dif[-1], np.tanh(inp)

def fit(x,y,weights,rng,nsteps=160):
    """Bias-free odd 5-12-1 tanh MLP. Both layers fitted by Adam."""
    weights=weights/weights.sum()
    w=rng.normal(0.,.34,(x.shape[1],12))
    v=rng.normal(0.,.01,12)
    params=[w,v]
    ma=[np.zeros_like(t) for t in params];mb=[z.copy() for z in ma]
    for k in range(1,nsteps+1):
        z=np.tanh(x@w)
        r=(z@v-y)
        e=weights*r/np.sqrt(1.+r*r)
        gw=x.T@((e[:,None]*v)*(1.-z*z))
        gv=z.T@e
        for i,g in enumerate([gw,gv]):
            g=g+1.e-6*params[i]
            ma[i]=.9*ma[i]+.1*g
            mb[i]=.999*mb[i]+.001*g*g
            lr=.012*(1-.8*k/nsteps)
            params[i]-=lr*(ma[i]/(1.-.9**k))/(np.sqrt(mb[i]/(1.-.999**k))+1e-8)
    return w,v,float(np.sqrt(weights@((np.tanh(x@w)@v-y)**2)))

def train(hist,lag,seed=681):
    """hist[0] is step one. Training origins are at least five steps old."""
    if len(hist)<lag+8:raise ValueError('increase warmup past forecast horizon')
    rng=np.random.default_rng(seed)
    arrays={};status={}
    # Use up to seven rolling origins distributed through the accepted history.
    origins=np.unique(np.linspace(max(5,min(10,len(hist)-lag-2)),len(hist)-lag,7,dtype=int))
    for name in GROUPS:
        feats=[];labels=[];weights=[]
        for j in origins:
            idx,m,d,phi=design(hist[j-5:j],name)
            if len(idx)==0:continue
            if len(idx)>384:
                # Keep strong variations and draw the rest uniformly.
                keep=np.unique(np.r_[np.argpartition(m,-192)[-192:],rng.choice(len(idx),192,replace=False)])
                idx,m,phi=idx[keep],m[keep],phi[keep]
            current=getattr(hist[j-1],name).ravel()[idx]
            future=getattr(hist[j+lag-1],name).ravel()[idx]
            y=((future-current)/lag-d[idx])/m
            feats.append(phi);labels.append(y);weights.append((m/m.max())**.75)
        if not feats:continue
        X=np.vstack(feats);Y=np.concatenate(labels);wt=np.concatenate(weights)
        w,v,err=fit(X,Y,wt,rng)
        arrays[name+'_w']=w;arrays[name+'_v']=v
        status[name]=dict(n=len(Y),weighted_train_rmse=err)
    return arrays,dict(groups=status,seed=seed,origins=origins.tolist(),targets=(origins+lag).tolist(),
                       max_training_step=len(hist),horizon=lag,delay=5,hidden=12)

def predicted(hist,lag,arrays,name):
    a=getattr(hist[-1],name)
    d=a-getattr(hist[-2],name)
    out=a+lag*d
    diff=0.
    if arrays is not None and name+'_w' in arrays:
        ids,m,_,phi=design(hist,name)
        delta=lag*m*(np.tanh(phi@arrays[name+'_w'])@arrays[name+'_v'])
        out.ravel()[ids]+=delta
        diff=float(np.linalg.norm(delta))
    if not np.isfinite(out).all():raise ArithmeticError('nonfinite temporal extrapolation')
    return out,diff

def jump(sc,hist,lag,dt,arrays):
    """Speculative initial state only. Reject if a microlayer event is known."""
    s=hist[-1].fork();f=s.wall
    if any(np.any(x.wall.delta>0.) or np.any(x.wall.generation) for x in hist[-5:]):
        raise ArithmeticError('outside trained regime: film or deposition history')
    first=f.age
    if any(abs(first-q*dt-x.wall.age)>1.e-15 for q,x in enumerate(hist[-1:-6:-1])):
        raise ArithmeticError('history requires equal actual physical step')
    if any(x.wall.sha!=f.sha for x in hist[-5:]):raise ArithmeticError('mesh change')
    info={}
    for name in GROUPS:
        value,difference=predicted(hist,lag,arrays,name)
        info['nonlinear_L2_'+name]=difference
        if name in ('a','af'):
            # Physical interval projection in speculative state only, never in the source.
            bound=np.clip(value,0.,1.)
            info['bounded_'+name]=int(np.sum(bound!=value))
            info['project_max_'+name]=float(np.max(abs(bound-value)))
            if name=='a':info['project_volume_m2']=float(sc.d.area@abs(bound-value))
            value=bound
        setattr(s,name,value)
    if info['project_max_a']>0.01:raise ArithmeticError('speculative VOF far outside [0,1]')
    av=s.a[f.cell]
    if ((av<=.1)!=(f.alpha<=.1)).any() or ((av>=.5)!=(f.alpha>=.5)).any():
        raise ArithmeticError('possible unresolved wall event')
    f.age+=lag*dt;f.step+=lag
    f.alpha=av.copy()
    f.Tw=f.surface(s.a,s.T)
    # p is a result of the projection, not a predictor input. At least one
    # ordinary fine step must precede a seam and compute it from scratch.
    return s,info

