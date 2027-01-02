"""Deterministic, two-time-level pure liquid AMR for the 3D CV4 mesh."""
import math,time,re,struct
from engine import require,pair,save,demand,stamp,clock
from leaf import np,geometry,state
from online import OnlineRecords,order
def config(c):
    require(type(c['recompute_on_drift'])==bool,'recompute_on_drift must be boolean')
    p=c['amr']
    keys=['check_steps','max_level','max_cells','batch_parents','min_batch']
    require(all(type(p[k])==int and p[k]>0 for k in keys),'AMR integers')
    require(p['check_steps']<=100 and p['max_level']<=7 and 341071<p['max_cells']<=1300000,'AMR limits')
    require(40<=p['near_um']<=p['rise_um']<=200 and .3<=p['band_mm']<p['release_mm']<=4,'AMR sizes')
    require(300<=p['corridor_um']<=800 and p['min_batch']<=p['batch_parents'],'AMR corridor or batch')
    return p

def rings(g,src,n):
    a,b=g['edges'];z=src.copy()
    for k in range(n):
        ii=z[b];jj=z[a]
        z[a[ii]]=True;z[b[jj]]=True
    return z

def occupied(x):
    # Summed-volume table in 0.10 mm bins. Cubes include the complete
    # swept front bounding cells. No interpolation of phase or source.
    def ids(p):
        return np.floor((p+[10.1,2.1,5.1])*10.).astype('i4')
    table=np.zeros((204,124,104),np.int32)
    table[tuple((ids(x)+1).T)]=1
    for axis in range(3):np.cumsum(table,axis=axis,dtype='i4',out=table)
    def search(c,r):
        lo=np.maximum(0,ids(c-r[:,None]))
        hi=np.minimum(np.array(table.shape)-1,ids(c+r[:,None])+1)
        a,b,d=lo.T;A,B,D=hi.T
        return (table[A,B,D]-table[a,B,D]-table[A,b,D]-table[A,B,d]+
                table[a,b,D]+table[a,B,d]+table[A,b,d]-table[a,b,d])>0
    return search

def plan(rec,p):
    g=rec.g;n=len(g['zone']);a=rec.alpha;prev=rec.prev
    ext=g['zone']==206
    h=np.cbrt(6*np.sqrt(2)*g['volume'])*1000
    X=g['x_m']*1000;x,y,z=X.T
    wet=(a>0)|(prev>0)
    i,j=g['edges']
    front=((a>0)&(a<1))|((prev>0)&(prev<1))
    diff=(a[i]>.5)!=(a[j]>.5)
    front[i[diff]]=True;front[j[diff]]=True
    mark=np.zeros(n,np.uint8)
    if not front.any():return mark,{'reason':'no interface'}
    if 'guard' not in g:
        w=np.zeros(n,bool);w[g['wall_owner']]=True
        g['guard']=rings(g,w,2)
    block=rings(g,wet,3)|g['guard']
    target=np.where(y<1.0,p['near_um'],p['rise_um'])*.001
    # Permanent approach region over the two mouths, on the liquid side.
    base=(np.hypot(abs(x)-1,z)<1.25)&(y<.75)
    # Background in the rise corridor: keep coarse mother cells from
    # spanning multiple front checks and all three reconstruction rings.
    dline=np.hypot(np.maximum(abs(x)-1,0.),z)
    coarse=p['corridor_um']*.001
    path=(dline<1.5+.5*h)&(h>coarse)
    speed=float(np.max(rec.speed[front])) if rec.speed is not None else 0.
    lead=speed*1.5e-7*p['check_steps']*1000
    band=p['band_mm']+lead
    away=p['release_mm']+lead
    require(math.isfinite(lead) and lead<=1.,'AMR travel exceeds 1 mm per check; reduce check_steps')
    close=occupied(X[front])
    # Only alter external-zone cells; never touch wall owners or either VOF history.
    eligible=ext&~block
    candidate=np.flatnonzero(eligible&(h>target)&(g['level']<p['max_level']))
    ix=candidate[base[candidate]|path[candidate]|close(X[candidate],band+h[candidate])]
    requested=len(ix);limit=min(p['batch_parents'],max(0,(p['max_cells']-n)//7))
    info=dict(cells=n,corridor_parents=int(path[ix].sum()),front=int(front.sum()),request=requested,travel_mm=lead,
              max_front_um=float(1000*h[front].max()),oversize_front=int(np.sum(front&ext&(h>target))),
              protected_oversize=int(np.sum(block&ext&(h>target)&base)))
    # Complete sets of eight leaves, all remote. Test temperature range
    # within each family and against its face neighbours. Preserve fast wakes.
    co=np.empty(0,'i4')
    kid=np.flatnonzero(g['parent_id']>=0)
    if len(kid):
        retain=(dline<1.5+2*h)&(2*h>coarse)
        # Avoid immediately undoing a level-balancing split. No eligible
        # child may face a finer active neighbour after a one-level collapse.
        lev=g['level']
        retain[i[lev[i]<lev[j]]]=True
        retain[j[lev[j]<lev[i]]]=True
        far=kid[eligible[kid]&~base[kid]&~retain[kid]&(rec.speed[kid]<.15)]
        far=far[~close(X[far],away+2*h[far])]
        if len(far):
            steep=abs(rec.temp[i]-rec.temp[j])>.05
            keep=np.ones(n,bool);keep[i[steep]]=False;keep[j[steep]]=False
            far=far[keep[far]]
            par=g['parent_id'];far=far[np.argsort(par[far])]
            _,first,num=np.unique(par[far],return_index=True,return_counts=True)
            fam=far[first[num==8,None]+np.arange(8)]
            fam=fam[np.ptp(rec.temp[fam],axis=1)<.05]
            co=fam[:p['batch_parents']].ravel()
    info.update(remote_families=int(len(co)//8))
    needed=1 if path[ix].any() else p['min_batch']
    if len(co)>=8*p['min_batch'] and (requested>limit or requested<needed):
        mark[co]=2
    elif requested>=needed:
        require(limit>=needed,'AMR budget exhausted; keep previous checkpoint and increase resources')
        if requested>limit:
            # Prefer currently threatened region before distant background.
            urgent=close(X[ix],np.full(len(ix),.30)+h[ix])
            ix=ix[np.lexsort((z[ix],x[ix],y[ix],-h[ix]/target[ix],~urgent))[:limit]]
        mark[ix]=1
    require(not np.any((mark>0)&(~ext|block|wet)),'nonliquid or protected marker')
    return mark,info

def audit(before,fields,g,after,refine):
    # The fine mesh differs by at most one generation per family.
    B,F=(before,g) if refine else (g,before)
    old,new=(fields,after) if refine else (after,fields)
    X=B['x_m'];Y=F['x_m']
    count,rem=divmod(len(Y)-len(X),7)
    require(count>0 and not rem,'unmatched leaf count')
    for shift in (.5,.234567,.88121):
        def keys(x):return np.ascontiguousarray(np.floor(x*1e10+shift).astype('<i4')).view('V12').ravel()
        _,left,right=np.intersect1d(keys(X),keys(Y),assume_unique=True,return_indices=True)
        if len(left)==len(X)-count:break
    require(len(left)==len(X)-count and np.max(np.abs(X[left]-Y[right]))<1e-12,'unchanged centroid count')
    drop=np.ones(len(Y),bool);drop[right]=False
    keep=np.ones(len(X),bool);keep[left]=False
    require(not keep[B['wall_owner']].any() and not drop[F['wall_owner']].any(),'film wall owner changed')
    small=np.flatnonzero(drop);par=F['parent_id'][small]
    require(np.all(par>=0) and np.all(np.unique(par,return_counts=True)[1]==8),'non-octet change')
    groups=small[np.argsort(par)].reshape(-1,8)
    mass=F['volume'][groups];V=mass.sum(1)
    weights=mass/V[:,None]
    center=(Y[groups]*weights[:,:,None]).sum(1)
    ix=np.flatnonzero(keep)
    idx=order(X[ix],B['zone'][ix],np.c_[center,F['zone'][groups[:,0]]])
    groups=groups[idx];weights=weights[idx]
    require(np.all(F['zone'][groups]==206) and np.array_equal(B['zone'][left],F['zone'][right]),'region changed')
    require(np.max(abs(V[idx]/B['volume'][ix]-1))<1e-7 and np.max(abs(F['volume'][right]/B['volume'][left]-1))<1e-7,'volume changed')
    diff=[]
    for k in range(3):
        if k<2:require(not new[k][small].any() and not old[k][ix].any(),'changed a cell containing vapor')
        diff.append(float(max(abs(old[k][left]-new[k][right]).max(),abs(old[k][ix]-(new[k][groups]*weights).sum(1)).max())))
    wi=order(B['wall_xyz_m'],B['wall_zone'],np.c_[F['wall_xyz_m'],F['wall_zone']])
    require(np.allclose(B['area_m2'],F['area_m2'][wi],rtol=1e-9,atol=1e-21) and np.array_equal(old[3],new[3][wi]),'wall area/history changed')
    def sums(G,S):
        wall=S[3];area=G['area_m2']
        return dict(gas_m3=float(G['volume']@S[0]),M1_m3=float(G['volume']@S[1]),
                    film_kg=float(area@(wall[:,0]*wall[:,22])),covered_m2=float(area[wall[:,0]>0].sum()),
                    max_film_m=float(wall[:,0].max()),cum_evap_kg=float(wall[:,12].sum()))
    a=sums(before,fields);b=sums(g,after)
    require(max(diff[:2])<1e-11 and diff[2]<1e-6,'AMR state discontinuity')
    for k in a:require(math.isclose(a[k],b[k],abs_tol=1e-20,rel_tol=1e-10),'AMR balance '+k)
    return dict(before=a,after=b,history_absmax=0,changed_families=count,alpha_error=diff[0],M1_error=diff[1],temperature_error_K=diff[2])

def choice(obj,name):
    names=[q for q in obj.allowed_values() if q.lower().replace(' ','-').replace('_','-')==name]
    require(bool(names),'missing Fluent setting '+name)
    obj.set_state(names[0])

def native(s,rec,mark,i):
    # Never pass the string "none" to a criterion. Both registers are
    # defined every time and disjoint by construction, including the empty one.
    m=np.zeros(len(mark),np.uint8);m[rec.ci]=mark
    (rec.ss/'amr.bin').write_bytes(struct.pack('<qi',i,len(m))+m.tobytes())
    demand(s,'dp_amr_mark')
    A=s.settings;ad=A.mesh.adapt
    choice(ad.set.adaption_method,'hanging-node')
    ad.set.maximum_refinement_level.set_state(7);ad.geometry.reconstruct_geometry.set_state(False)
    regs=A.solution.cell_registers
    for tag,n in [('a1_refine',1),('a1_coarsen',2)]:
        if tag not in regs.get_object_names():regs.create(name=tag)
        reg=regs[tag];choice(reg.type.option,'field-value');field=reg.type.field_value
        choice(field.field,'udm-63');choice(field.derivative.option,'none');choice(field.scaling.option,'none')
        choice(field.option.option,'in-range')
        field.option.in_range.value1.set_state(n-.25);field.option.in_range.value2.set_state(n+.25)
    ad.manual_refinement_criteria.set_state('a1_refine')
    ad.manual_coarsening_criteria.set_state('a1_coarsen')
    require(ad.manual_refinement_criteria.get_state()=='a1_refine' and ad.manual_coarsening_criteria.get_state()=='a1_coarsen','criteria mismatch')
    tr=rec.ss/'native.trn';pos=tr.stat().st_size
    ad.list_adaption_cells()
    for tick in range(100):
        with tr.open('rb') as fh:fh.seek(pos);txt=fh.read().decode(errors='ignore')
        if re.search('marked for both'+r'\s*:\s*\d+',txt):break
        time.sleep(.03)
    for key,num in [('refinement',int((m==1).sum())),('coarsening',int((m==2).sum())),('both',0)]:
        got=re.findall('marked for '+key+r'\s*:\s*(\d+)',txt)
        require(len(got)==1 and int(got[0])==num,'AMR selection mismatch '+str((key,num,got))+' '+txt[-400:])
    demand(s,'dp_before_adapt')
    start=time.perf_counter()
    ad.adapt_mesh()
    return time.perf_counter()-start

def boundary(s,rec,cp,t,i,p,event):
    if cp.anchor.get('amr_done') and cp.anchor['step']==i:return rec
    begin=time.perf_counter();ss=rec.ss;d=cp.d
    try:m,info=plan(rec,p)
    except Exception as ex:
        event(d,'amr_failed',step=i,mode='selection',reason=str(ex))
        raise
    requested=int((m!=0).sum())
    event(d,'amr_check',step=i,time_s=t,marked=requested,check_s=time.perf_counter()-begin,**info)
    if info.get('oversize_front',0):
        print('AMR RESOLUTION',i,'above target',info['oversize_front'],'max um',info['max_front_um'],flush=True)
    if not requested:return rec
    mode='refine' if m.max()==1 else 'coarsen'
    print('AMR',i,mode,requested,info,flush=True)
    other=None
    try:
        require(stamp(s)==(t,i) and cp.step==i,'AMR clock before')
        if i>cp.anchor['step']:
            pre=ss/'amr_pre';save(s,pre);cp.save_mesh(pre)
        native_s=native(s,rec,m,i)
        require(stamp(s)==(t,i),'AMR clock after')
        pending=ss/'amr_candidate';cas,dat=pair(pending)
        s.settings.file.write_case_data(file_name=cas.as_posix())
        u,k=clock(dat)
        require(k==i and abs(u-t)<1e-13,'AMR stored clock')
        g=geometry(cas);n=len(g['zone'])
        require(n<=p['max_cells'] and int(g['level'].max())<=p['max_level'],'AMR resource budget')
        data=state(g,dat)
        result=audit(rec.g,(rec.alpha,rec.prev,rec.temp,rec.history),g,data,mode=='refine')
        demand(s,'tana_dp3_resume')
        demand(s,'tana_dp3_step_trace_on')
        other=OnlineRecords(d,cas,ss,rec.n,g=g,initial=data)
        other.arm(s,t,i)
        require(stamp(s)==(t,i),'AMR rebind clock')
        cp.save_mesh(pending,True)
        event(d,'amr_ok',step=i,time_s=t,mode=mode,old_cells=rec.nc,new_cells=n,native_s=native_s,
              elapsed_s=time.perf_counter()-begin,grid=other.grid,**result)
        print('AMR OK',i,rec.nc,n,result,flush=True)
        rec.close()
        return other
    except Exception as exc:
        if other is not None:other.close()
        event(d,'amr_failed',step=i,mode=mode,reason=str(exc))
        raise
