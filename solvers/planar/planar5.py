"""Verified-window planar controller. Start at the conditioned two-cap benchmark.
Results are for research only. Save full pressure, paired face and wall history.
Every speculative interval is checked against a serial solve and falls back to
that solve on failure. Timed kernel speed is separate from verification cost."""
from time5 import *
def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def snapshot(p,sc,x,mp,index,thermal):
    p.mkdir()
    x.save(p/'state.npz',sc.cfg)
    names=['state.npz']
    if mp is not None:
        with (p/'mesh.npz').open('xb') as g:g.write(sc.d.file.read_bytes())
        with (p/'mapping.npz').open('xb') as g:np.savez_compressed(g,**{k:v for k,v in mp.items() if k!='path'})
        names+=['mesh.npz','mapping.npz']
    write(p/'ready.json',dict(version=6,amr=mp is not None,cfg=asdict(sc.cfg),thermal=thermal,
            hashes={k:digest(p/k) for k in names},base=digest(MESH),time=x.wall.age,index=index))
def restore(p):
    r=json.loads((p/'ready.json').read_text())
    if r['version']!=6 or r['base']!=digest(MESH) or any(digest(p/k)!=v for k,v in r['hashes'].items()):raise ValueError('Checkpoint file mismatch')
    cfg=Config(**r['cfg'])
    sc=Scene(p/'mesh.npz' if r['amr'] else MESH,cfg)
    mp=None
    if r['amr']:
        with np.load(p/'mapping.npz',allow_pickle=False) as g:mp=dict(g)
        mp['path']=MESH.resolve()
    x=sc.restore(p/'state.npz')
    if x.wall.age!=r['time'] or x.wall.step!=r['index']:raise ValueError('clock or index mismatch')
    return sc,x,mp,r
def additional_checks(sc,test,ref):
    a,b=test.s,ref.s
    e=rel(a.q*a.af,b.q*b.af)
    gas_cum=abs(a.wall.evap.sum()-b.wall.evap.sum())
    ledgers={k:maxabs(getattr(a.wall,k)-getattr(b.wall,k)) for k in ('evap','deposit','returned')}
    ok=e<.03 and rel(a.out,b.out)<.03 and gas_cum<1.e-12 and max(ledgers.values())<1e-12
    return ok,dict(vapor_flux_end=e,film_cumulative_diff=gas_cum,**ledgers)
def execute(a):
    if not __debug__ or min(a.steps,a.window,a.slices,a.workers)<1 or a.ratio<2 or a.tail<1 or a.rings<0 or not 0.<a.ns<=1000:raise ValueError('settings')
    if a.slices>1 and a.workers<2:raise ValueError('need 2 or more workers')
    dt=a.ns*1.e-9
    p=make_folder('controller')
    write(p/'command.json',vars(a))
    if a.resume:
        sc,x,mp,r=restore(a.resume)
        if a.source_co is not None and a.source_co!=sc.cfg.source_co:raise ValueError('source Co mismatch')
        if a.thermal and a.thermal!=r['thermal']:raise ValueError('thermal setting differs')
        if (a.theta is not None and a.theta!=sc.cfg.theta_deg) or (a.dynamic and not sc.cfg.dynamic) or (a.film and sc.cfg.film!=a.film):raise ValueError('physical settings differ')
        a.thermal=r['thermal'];a.amr=a.amr or r['amr']
    else:
        a.thermal=a.thermal or 'native'
        sc=Scene(cfg=Config(theta_deg=90. if a.theta is None else a.theta,dynamic=a.dynamic,film='b24',source_co=0.8 if a.source_co is None else a.source_co))
        x=sc.initial();mp=None
    write(p/'effective.json',dict(config=asdict(sc.cfg),thermal=a.thermal,amr=a.amr,dt=dt))
    start=x.wall.step
    done=0; rec=[]; summaries=[]
    begin=now()
    while done<a.steps:
        tick=now()
        n=min(a.window,a.steps-done)
        z=p/('window_%06d'%(start+done))
        z.mkdir()
        remap=dict(changed=False,n=sc.d.N)
        if a.amr and (mp is not None or start+done>=a.refine_after):
            sc,x,mp,remap=adapt(sc,x,z/'grid.npz',rings=a.rings,old=mp,thermal=a.thermal)
        remap['cost']=now()-tick
        write(z/'mesh.json',remap)
        k=min(n,a.slices)
        if k>1:short(sc,x,2,dt)
        ref=run(sc,x,n,dt)
        save_runs(z,'reference',ref)
        chosen=ref
        summary=dict(start=start+done,n=n,ncell=sc.d.N,serial=ref.sec,k=k,selected='serial',mesh_s=remap['cost'])
        if k>1:
            try:
                alt=run(sc,x,n,dt,k,a.workers,a.ratio,a.tail,a.reuse,a.lead)
                ev,detail=audit(sc,x,alt,ref)
                extra,metrics=additional_checks(sc,alt,ref)
                rows(z/'errors.csv',detail)
                save_runs(z,'trial',alt)
                summary.update(ev,**metrics,extra_checks=extra,candidate_s=alt.sec,kernel_ratio=ref.sec/alt.sec)
                if ev['valid'] and extra:
                    chosen=alt
                    summary['selected']='verified_slices'
                else:summary['selected']='serial_fallback'
                del alt
            except (ValueError,ArithmeticError,RuntimeError) as ex:
                summary.update(selected='serial_fallback',reason=str(ex))
        x=chosen.s
        for j,b in enumerate(chosen.records,1):
            rec.append(dict(b,inner_step=b['step'],step=start+done+j))
        x.wall.step=start+done+n
        done+=n
        del chosen,ref
        snapshot(z/'checkpoint',sc,x,mp,x.wall.step,a.thermal)
        summary.update(cost_with_reference_and_save=now()-tick,time=x.wall.age)
        write(z/'summary.json',summary)
        summaries.append(summary)
        print('accepted',x.wall.step,summary['selected'],x.wall.age,flush=True)
    rows(p/'steps.csv',rec);rows(p/'windows.csv',summaries)
    write(p/'complete.json',dict(accepted=done,total_after_setup_s=now()-begin,final=str((z/'checkpoint').relative_to(p))))
    return z/'checkpoint'
def parser():
    c=argparse.ArgumentParser(description=__doc__)
    c.add_argument('--steps',type=int,default=24)
    c.add_argument('--window',type=int,default=24)
    c.add_argument('--ns',type=float,default=7.8125)
    c.add_argument('--slices',type=int,default=1)
    c.add_argument('--reuse',action='store_true',help='reuse worker pressure preconditioners inside a window')
    c.add_argument('--lead',type=int,default=0,help='shift only a two-slice seam, in ticks')
    c.add_argument('--workers',type=int,default=2)
    c.add_argument('--ratio',type=int,default=4)
    c.add_argument('--tail',type=int,default=2)
    c.add_argument('--amr',action='store_true')
    c.add_argument('--rings',type=int,default=2)
    c.add_argument('--thermal',choices=['native'])
    c.add_argument('--refine-after',type=int,default=0,help='on first window boundary at or after this step')
    c.add_argument('--resume',type=Path)
    c.add_argument('--dynamic',action='store_true')
    c.add_argument('--theta',type=float)
    c.add_argument('--film',choices=['b24'])
    c.add_argument("--source-co",type=float,help="Reject and subdivide, do not scale sources. Default 0.8")
    return c
if __name__=='__main__':execute(parser().parse_args())
