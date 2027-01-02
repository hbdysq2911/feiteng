"""Accepted branches. A retry appends a new branch without deleting earlier diagnostics."""
import sqlite3,json,zlib,math
from pathlib import Path

def dbopen(path):
    con=sqlite3.connect(path)
    con.execute('PRAGMA journal_mode=WAL')
    con.execute('CREATE TABLE IF NOT EXISTS history(id INTEGER PRIMARY KEY, parent INTEGER, step INTEGER, metrics TEXT, wall BLOB)')
    return con
def append(con,prev,row,raw):
    with con:
        return con.execute('INSERT INTO history(parent,step,metrics,wall) VALUES (?,?,?,?)',
            (prev,row['step'],json.dumps(row,allow_nan=False),zlib.compress(raw,1))).lastrowid
def branch(con,head):
    # row ids decrease strictly towards the root. Preserve time ordering for quadrature.
    sql='''WITH RECURSIVE chain(id,parent,step) AS (
    SELECT id,parent,step FROM history WHERE id=?
    UNION ALL SELECT r.id,r.parent,r.step FROM history r JOIN chain c ON r.id=c.parent WHERE r.id<c.id
    ) SELECT h.id,h.metrics FROM chain c JOIN history h ON c.id=h.id ORDER BY c.id'''
    previous=None
    for rid,txt in con.execute(sql,(head,)):
        row=json.loads(txt)
        if previous is not None and (row['step']!=previous['step']+1 or
                abs(row['t']-previous['t']-row['dt_s'])>2e-12):raise ValueError('Step or clock discontinuity')
        previous=row
        yield rid,row
    if head and (not previous or rid!=head):raise ValueError('Missing accepted head')

def event(w,row):
    if w.get('td') is not None:return
    if row['valid'] and row['attached']:w['wet']=True
    if row['valid'] and not row['attached'] and w.get('wet'):
        f=w.setdefault('free',[])
        f.append([row['step'],row['t'],row['d_mm']])
        if len(f)==3:w.update(step=f[0][0],td=f[0][1],diameter=f[0][2])
    else:w['free']=[]

def wall_values(data,step,t):
    import numpy as np
    raw=np.frombuffer(data,dtype='<f8')
    if raw.size<15 or raw[0]!=6202701 or raw[1]!=step or abs(raw[2]-t)>2e-12 or raw[4]!=10 or raw[3]*10!=len(raw)-5:
        raise ValueError('Wrong wall record or clock')
    u=raw[5:].reshape(-1,10)
    if not np.isfinite(raw).all() or set(u[:,0])!={37,40} or min(u[:,3])<=0 or max(abs(u[:,8]-t))>2e-12:
        raise ValueError('Bad coupled faces')
    return u

def parse(B,run,text,info,watch,m,ranks,epoch):
    t,step=info['end']
    ss=B.records(text,'SCALE');patch=B.records(text,'ASC APPLIED')
    if len(ss)!=1 or '[SCALE_IO_ERROR]' in text or 'reason=no_accepted' in text:raise RuntimeError('Missing observation or commit')
    u=ss[0]
    if int(u['step'])!=step or abs(float(u['t'])-t)>2e-12 or int(u['ranks'])!=ranks:raise RuntimeError('Bad rank count or clock')
    if not math.isclose(float(u['capacity_m3'])*1e9,m['capacity_mm3'],rel_tol=2e-6):raise RuntimeError('Wrong pit volume')
    raw=(run/'reports/scale_latest.bin').read_bytes()
    wall=wall_values(raw,step,t)
    if int(u['walls'])!=len(wall):raise RuntimeError('Incomplete wall data')
    if '[ASC AUTO PATCH]' in text and not patch:raise RuntimeError('Missing axis impulse')
    w=watch[0]
    return dict(info,step=step,t=t,age_ms=(t-.1)*1000,epoch=epoch,ranks=ranks,
        pit_mm3=float(u['pit_m3'])*1e9,pool_mm3=float(u['pool_m3'])*1e9,Qfilm_W=float(u['Qfilm_W']),
        Tw_max_K=float(max(wall[:,4])),delta_max_m=float(max(wall[:,5])),valid=int(w['valid']),attached=int(w['attached']),
        d_mm=float(w['diameter50_mm']),x_m=float(w['x50_m']),watch=w,axis=patch,
        axis_mass_kg=sum(float(p['delta_total_mass_kg']) for p in patch),
        axis_added_vapor_kg=sum(float(p['added_vapor_kg']) for p in patch)),raw
