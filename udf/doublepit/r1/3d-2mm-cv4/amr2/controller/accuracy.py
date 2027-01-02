"""Offline CV4 AMR paired-run audit. Usage: python -B accuracy.py REFERENCE CANDIDATE.

Both runs must start with byte-identical CFF inputs. Curves are linear between
samples only for comparison, never fed back into Fluent. Film flux is integrated
as a per-accepted-step rate. _pct means percentage points of the named reference.
Requires the existing CV4 AMR1 readers, numpy, h5py, Pillow and psutil.
"""
from pathlib import Path
import csv, hashlib, json, math, os, sys
from functools import lru_cache
import numpy as np
import h5py

def _readers():
    old = sys.path[:]
    local = Path(__file__).resolve().parent
    package = Path(os.environ.get("CV4_READERS") or (local if (local/"leaf.py").is_file() else local.parents[3] /
                          "08_Releases/DoubleB6/DoubleB6_3D_CV4_AMR1"))
    try:
        sys.path.insert(0, str(package))
        from leaf import geometry, state
        from records import walls, unpack, span, clock, pair
        from online import order
        return geometry, state, walls, unpack, span, clock, pair, order
    finally:
        sys.path[:] = old

geometry, state, walls, unpack, span, clock, pair, order = _readers()
TIME_EPS = 1.e-12   # s, well below solver's 0.1 ns minimum
WALL = (35, 38, 39)
TEMP = ['Tw%d_K' % k for k in WALL]
SKIP = set('solve_s amr_s controller_s record_s snapshot_s cycle_s archive session grid'.split())
CELLS = [26,27,28,29,41,42,46,47,48,49,50,53,64,65,66]

def need(cond, text):
    if not cond:
        raise ValueError(text)

def peak(a):
    v = float(np.max(np.abs(a)))
    need(math.isfinite(v), "Nonfinite value")
    return v

def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for part in iter(lambda: f.read(1048576), b""):
            h.update(part)
    return h.hexdigest()

@lru_cache(maxsize=2)
def _start(cas, dat, file_hashes):
    g = geometry(cas)
    a, prev, _, w = state(g,dat)
    z = g['zone']
    p = z == 206
    out = dict(vapor_m3=float(g['volume'] @ a), pit_outside_m3=float(g['volume'][p] @ a[p]),
               delta_max_m=float(w[:,0].max()), film_evap_cum_kg=float(w[:,12].sum()),
               min_bulk_volume_m3=float(g['volume'][p].min()),
               bulk_volume_m3=float(g['volume'][p].sum()))
    for k,t in zip(WALL,TEMP):
        q = g['wall_zone']==k
        out[t] = float(np.average(w[q,16],weights=g['area_m2'][q]))
    return out

class Run:
    def __init__(self, d):
        self.d = Path(d)
        self.input = pair(self.d/'checkpoints/input')
        self.hash = [digest(p) for p in self.input]
        self.t0, self.k0 = clock(self.input[1])
        with (self.d/'monitor.csv').open(encoding="utf-8-sig",newline="") as fp:
            self.rows = list(csv.DictReader(fp))
        need(self.rows, 'Empty monitor.csv')
        self.q = {k:np.asarray([float(r[k]) for r in self.rows]) for k in self.rows[0] if k not in SKIP}
        q = self.q
        need(all(np.isfinite(col).all() for col in q.values()),'Nonfinite monitor')
        need(np.array_equal(q['step'], self.k0+1+np.arange(len(self.rows))), 'Missing/duplicated steps')
        need(np.all(q['dt_s']>0) and peak(np.diff(np.r_[self.t0,q['time_s']])-q['dt_s'])<TIME_EPS,
             'Nonpositive or inconsistent physical step')
        self.time = np.r_[0.,np.cumsum(q['dt_s'])]
        need(peak(q['time_s']-self.t0-self.time[1:])<TIME_EPS, 'Cumulative time mismatch')
        self.film = np.r_[0.,np.cumsum(q['film']*q['dt_s'])]
        need(np.allclose(self.film[1:],q['film_source_cum_kg'],rtol=1e-11,atol=1e-26),
             'Film integral disagrees with monitor')
        m = json.loads((self.d/'current.json').read_bytes())
        self.last = int(q['step'][-1])
        self.cas,self.dat=pair(self.d/m['base'])
        t,k=clock(self.dat)
        need(m['step']==self.last==k and abs(t-q['time_s'][-1])<TIME_EPS, 'Final CFF is not at the accepted endpoint')
        self.final_hashes=(digest(self.cas),digest(self.dat))
        need(self.final_hashes==(m['hash']['case'],m['hash']['data']), 'CFF checksum mismatch')

    def grid(self, row):
        name = row['grid']
        need(name.isidentifier(),'Invalid grid key')
        with np.load(self.d/'grids'/(name+'.npz'),allow_pickle=False) as g:
            return {k:g[k] for k in ['wall_zone','wall_xyz_m','area_m2']}
    
    def wall(self, row):
        step=int(row['step'])
        with np.load(self.d/'wall'/('%08d.npz'%step),allow_pickle=False) as w:
            need(int(w['step'])==step and abs(float(w['time_s'])-float(row['time_s']))<TIME_EPS
                 and str(w['grid'])==row['grid'], 'Wall clock or grid mismatch')
            a=w['udm20_48']
        need(a.shape==(29,30484) and np.isfinite(a).all() and (a[11]==73224).all() and
             (a[28]==step).all() and peak(a[4]-float(row['time_s']))<TIME_EPS, 'Bad wall history')
        return a

    def summary(self,end):
        q=self.q
        ix=self.time[1:]<=end+TIME_EPS
        need(ix.any(), 'No accepted sample before common endpoint')
        di,at=q['detached'][ix],q['attached'][ix]
        def at_event(test):
            ii=np.flatnonzero(test)
            return None if not len(ii) else float(q['age_ms'][ii[0]])
        event = dict(first_detached_signal_ms=at_event(di>0),
                     possible_merge_ms=at_event(np.r_[False,(at[:-1]>=2)&(at[1:]==1)&(di[1:]==0)]),
                     attached_final=int(at[-1]),detached_final=int(di[-1]))
        pres = dict(min_Pa=float(q['pabs_min_Pa'][ix].min()),max_Pa=float(q['pmax_Pa'][ix].max()))
        log=[json.loads(s) for s in (self.d/'events.jsonl').read_text('utf8').splitlines() if s.strip()]
        amr=[s for s in log if s['event']=='amr_ok']
        out=dict(steps=len(self.rows),first_step=self.k0+1,last_step=self.last,elapsed_s=float(self.time[-1]),
                 retries=int(q['retries'].sum()),peak_joint_Co=float(q['joint_raw_Co'].max()),
                 dt_min_s=float(q['dt_s'].min()),dt_max_s=float(q['dt_s'].max()),
                 film_integral_kg=float(np.interp(end,self.time,self.film)),
                 active_faces_max=int(q['active_faces'].max()),active_cells_final=int(q['active_cells'][-1]),
                 amr_count=len(amr),amr_modes=[s['mode'] for s in amr])
        for key in ('history_absmax','alpha_error','M1_error','temperature_error_K'):
            out['amr_max_'+key]=max((float(s[key]) for s in amr),default=None)
        for key in ('gas_m3','film_kg','cum_evap_kg','covered_m2','max_film_m'):
            out['amr_max_delta_'+key]=max((abs(s['after'][key]-s['before'][key]) for s in amr),default=None)
        return out,pres,event

def wall_map(a,b):
    wi=order(a['wall_xyz_m'],a['wall_zone'],np.c_[b['wall_xyz_m'],b['wall_zone']])
    need(np.allclose(a['area_m2'],b['area_m2'][wi],rtol=1.e-9,atol=1.e-23),'Changed wall areas')
    return wi

def _matched_walls(x,y,same):
    # Compare UDM metadata (including step) only for identical schedules.
    peak29=np.zeros(29)
    i=j=0
    pair_grid=None
    matches=[]
    while i<len(x.rows) and j<len(y.rows):
        dt=x.time[i+1]-y.time[j+1]
        if dt<-TIME_EPS:
            i+=1
            continue
        if dt>TIME_EPS:
            j+=1
            continue
        a,b=x.rows[i],y.rows[j]
        key=(a['grid'],b['grid'])
        if key!=pair_grid:
            wi=wall_map(x.grid(a),y.grid(b))
            pair_grid=key
        u=x.wall(a)
        v=y.wall(b)
        peak29=np.maximum(peak29,np.max(abs(u-v[:,wi]),axis=1))
        matches.append([int(a['step']),int(b['step'])])
        i+=1
        j+=1
    if same:
        need(len(matches)==len(x.rows),'Incomplete same-step wall comparison')
    w=dict(matched_wall_steps=len(matches),last_wall_pair=matches[-1] if matches else None)
    for k,n in [(0,'wall_thickness_m'),(15,'wall_q_W_m2'),(16,'wall_temperature_K')]:
        w[n]=float(peak29[k]) if matches else None
    w['wall29']=peak29.tolist() if same else None
    return w

@lru_cache(maxsize=2)
def _fields(cas,dat,file_hashes):
    # Reconstruct the true active topology from the saved CFF. The old NPZ
    # numbering need not match the solver's ordering at checkpoint write.
    g=geometry(cas)
    ids=g['active_id']
    n=g['cff_count']
    z=g['zone']
    fluid=z!=125
    with h5py.File(dat) as f:
        r=f['results/1']
        c=r['phase-1/cells']
        a=unpack(r['phase-3/cells/SV_VOF'],n)[ids[fluid]]
        T=unpack(c['SV_T'],n)[ids]
        q={name:unpack(c['SV_'+name],n)[ids[fluid]] for name in 'PUVW'}
        u=np.full((n,len(CELLS)),np.nan)
        for ds in c['SV_UDM_I'].values():
            first=span(ds).start
            # Contiguous HDF5 reads avoid one decompression per selected column.
            for i in range(0,len(ds),32768):
                block=ds[i:i+32768]
                u[first+i:first+i+len(block)]=block[:,CELLS]
        q.update({'UDM'+str(k):u[ids[fluid],j] for j,k in enumerate(CELLS)})
        q['alpha_v']=a
        w=walls(f,g['wall_id'])
    keys=('x_m','zone','volume','wall_zone','wall_xyz_m','area_m2')
    return {k:g[k] for k in keys},T,q,w

def _final(run):
    g,T,q,w=_fields(run.cas,run.dat,run.final_hashes)
    z=g['zone']
    fluid=z!=125
    a=q['alpha_v']
    last=run.rows[-1]
    with np.load(run.d/'grids'/(last['grid']+'.npz')) as g0:
        ci=order(g['x_m'],z,np.c_[g0['x_m'],g0['zone']])
        wi=wall_map(g,g0)
    with np.load(run.d/'fields'/('%08d.npz'%run.last)) as data:
        need(str(data['grid'])==last['grid'] and int(data['step'])==run.last
             and abs(float(data['time_s'])-float(last['time_s']))<TIME_EPS,'Final field metadata')
        audit=dict(T_K=peak(T-data['T_K'][ci]),alpha_v=peak(a-data['alpha_v'][ci[fluid]]),
                   wall29=peak(w-run.wall(last).T[wi]))
    need(audit['T_K']<=1e-7 and audit['alpha_v']<=1e-11 and audit['wall29']==0., 'CFF/monitor mismatch')
    need(all(np.isfinite(v).all() for v in q.values()),'Invalid CFF cell fields')
    return g['x_m'],z,g['volume'],T,q,audit

def _cells(x,y):
    xx,z,v,t,q,audit=_final(x)
    yy,k,u,s,h,check=_final(y)
    meta={'final_cff_vs_online':[audit,check]}
    if len(z)!=len(k):
        return None,meta
    try:
        ii=order(xx,z,np.c_[yy,k])
    except (ValueError, RuntimeError):
        return None,meta
    if not np.allclose(v,u[ii],rtol=1.e-8,atol=1.e-29):
        return None,meta
    fluid=z!=125
    index=np.full(len(k),-1,dtype=np.int64)
    index[k!=125]=np.arange(fluid.sum())
    imap=index[ii[fluid]]
    need(np.all(imap>=0),'Fluid zones mismatch')
    out={key:peak(q[key]-h[key][imap]) for key in q}
    out['T_K']=peak(t-s[ii])
    out['T_Cu_K']=peak(t[~fluid]-s[ii[~fluid]])
    out['T_fluid_K']=peak(t[fluid]-s[ii[fluid]])
    meta['aligned_cells']=len(z)
    meta['aligned_fluid_cells']=int(fluid.sum())
    return out,meta

def compare(baseline, candidate):
    """Compare completed benchmark branches. Result is safe for json.dumps(...,allow_nan=False).

    Monitor values and wall29 are maxima of absolute pointwise differences at
    all accepted steps with equal schedules. cell is the final field difference
    or None for nonmatching meshes/end times. events are monitor signals only.
    """
    x,y=Run(baseline),Run(candidate)
    need(x.hash==y.hash and x.k0==y.k0 and abs(x.t0-y.t0)<TIME_EPS, 'Different CFF start, do not compare')
    start=dict(_start(*x.input,tuple(x.hash)))
    end=min(x.time[-1],y.time[-1])
    same_end=bool(abs(x.time[-1]-y.time[-1])<TIME_EPS)
    same=(same_end and len(x.time)==len(y.time) and
          np.array_equal(x.q['dt_s'],y.q['dt_s']))
    detail={'start':start,'input_sha256':x.hash,'start_step':x.k0,'start_time_s':x.t0,
            'common_elapsed_s':float(end),'common_end_age_ms':float((x.t0-.1+end)*1000)}
    rx,px,ex=x.summary(end)
    ry,py,ey=y.summary(end)
    detail.update(baseline=rx,candidate=ry)
    # The union of knots captures the exact maximum of the piecewise-linear
    # difference on the shared interval. Snap only roundoff at a matched end.
    tx=x.time.copy()
    ty=y.time.copy()
    if same_end:
        tx[-1]=ty[-1]=end
    knots=np.unique(np.r_[tx[tx<=end],ty[ty<=end]])
    def curve(name):
        a=np.interp(knots,tx,np.r_[start[name],x.q[name]])
        b=np.interp(knots,ty,np.r_[start[name],y.q[name]])
        return a,b
    def curves(name, floor):
        a,b=curve(name)
        gap=peak(a-b)
        ref=peak(a)
        detail[name]={'baseline_peak':ref,'candidate_peak':peak(b),'abs_max':gap,
                      'max_gap_age_ms':float((x.t0-.1+knots[np.argmax(abs(a-b))])*1.e3),
                      'relative_floor':float(floor)}
        return gap,None if ref<=floor else 100.*gap/ref
    eps=64*np.finfo(float).eps
    outside,outpct=curves('pit_outside_m3',eps*start['bulk_volume_m3'])
    total,totpct=curves('vapor_m3',eps*start['bulk_volume_m3'])
    detail['outside_below_one_initial_bulk_cell']=bool(
        detail['pit_outside_m3']['baseline_peak'] < start['min_bulk_volume_m3'])
    tw={t:peak(np.subtract(*curve(t))) for t in TEMP}
    dm,dm_pct=curves('delta_max_m',0.)
    film_ref=float(np.interp(end,tx,x.film))
    film_candidate=float(np.interp(end,ty,y.film))
    fm=abs(film_ref-film_candidate)
    film_floor=max(1e-26,eps*abs(start['film_evap_cum_kg']))
    fpct=None if abs(film_ref)<=film_floor else 100.*fm/abs(film_ref)
    detail['film_floor_kg']=float(film_floor)
    detail['film_curve_max_abs_kg']=peak(np.interp(knots,tx,x.film)-np.interp(knots,ty,y.film))
    for key,run,times,f in [('baseline',x,tx,film_ref),('candidate',y,ty,film_candidate)]:
        f_history=float(np.interp(end,times,np.r_[start['film_evap_cum_kg'],run.q['film_evap_cum_kg']]))-start['film_evap_cum_kg']
        detail[key].update(film_integral_kg=f,film_history_change_kg=f_history,
                           film_integral_history_gap_kg=abs(f_history-f))
    monitor=None
    if same:
        need(x.q.keys()==y.q.keys(),'Monitor columns differ')
        monitor={k:peak(x.q[k]-y.q[k]) for k in x.q}
    walls_info=_matched_walls(x,y,same)
    cells=None
    if same_end:
        cells,cmeta=_cells(x,y)
        detail.update(cmeta)
    for q in (rx,ry):
        q['common_duration_s']=float(end)
    return dict(same_start=True,same_end=same_end,same_dt=same,monitor=monitor,
                cell=cells,outside_pct=outpct,outside_abs_m3=outside,
                vapor_pct=totpct,vapor_abs_m3=total,film_pct=fpct,film_abs_kg=fm,
                Tw_K=tw,Tw_max_K=max(tw.values()),delta_max_abs_m=dm,delta_max_pct=dm_pct,
                pressure={'baseline':px,'candidate':py,'min_change_Pa':py['min_Pa']-px['min_Pa'],
                          'max_change_Pa':py['max_Pa']-px['max_Pa']},
                events={'baseline':ex,'candidate':ey,'validated':False},
                detail=detail,**walls_info)

if __name__=='__main__':
    if len(sys.argv)!=3:
        raise SystemExit('usage: python -B accuracy.py REFERENCE CANDIDATE')
    print(json.dumps(compare(*sys.argv[1:]),ensure_ascii=False,allow_nan=False,indent=2))

