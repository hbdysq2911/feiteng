"""Pressure projection of a saved CFF face-volume flux, with a phase-change source."""
from precision import *
from change import geometry,assemble,phase_values,topology,load_array
import h5py,gc

def net_flux(cas,dat,n,rl,rv):
    with h5py.File(cas,'r') as f:
        m=f['meshes/1']
        c=topology(m['cells']);zones=topology(m['faces'])
        nf=max(hi for lo,hi in zones.values())
        off=c[125][1]
        i=load_array(m['faces/c0'],nf,'i4')-1-off
        j=load_array(m['faces/c1'],nf,'i4')-1-off
        xy=m['nodes/coords/1'][:]
        edges=m['faces/nodes/1/nodes'][:].astype('i4').reshape(-1,2)-1
    interior=j>=0
    fluid=i>=0
    assert (fluid[interior]).all() and i.max()==n-1
    assert np.all(np.bincount(i[fluid],minlength=n)+np.bincount(j[interior],minlength=n)==3)
    with h5py.File(dat,'r') as f:
        g=f['results/1/phase-1']
        Q=load_array(g['faces/SV_VFLUX'],nf,'f8',fill=np.nan)
        mdot=load_array(g['cells/SV_MASS_TRANSFER'],n,'f8',start=off,fill=np.nan)
    out=slice(*zones[40])
    assert np.isfinite(Q[interior]).all() and np.isfinite(Q[out]).all()
    assert np.isfinite(mdot).all()
    rest=fluid&(~interior);rest[out]=False
    assert np.max(abs(np.nan_to_num(Q[rest],nan=0.)),initial=0.)==0.
    missing=int(np.isnan(Q[rest]).sum())
    Q[rest]=0.
    net=np.bincount(i[fluid],Q[fluid],minlength=n)-np.bincount(j[interior],Q[interior],minlength=n)
    outlet=Q[out].sum()
    assert abs(net.sum()-outlet)<1.e-11*np.sum(abs(Q[fluid]))
    # Three incident edges give the centroid and three triangular sectors.
    p=xy[edges[:,0]];q=xy[edges[:,1]];mid=(p+q)*.5
    center=np.empty((n,2))
    for k in (0,1):
        center[:,k]=(np.bincount(i[fluid],mid[fluid,k],minlength=n)
                    +np.bincount(j[interior],mid[interior,k],minlength=n))/3.
    def area(index,mask):
        a=p[mask]-center[index[mask]];b=q[mask]-center[index[mask]]
        val=.5*abs(a[:,0]*b[:,1]-a[:,1]*b[:,0])
        return np.bincount(index[mask],val,minlength=n)
    vol=area(i,fluid)+area(j,interior)
    assert (vol>0).all()
    source=vol*mdot*(1./rv-1./rl)
    defect=source-net
    norm=np.linalg.norm
    den=norm(net)*norm(source)
    cos=float(net@source/den) if den else None
    diagnostics=dict(ninterior=int(interior.sum()),nwall_missing=missing,area_m2=float(vol.sum()),
        nonzero_mdot=int(np.count_nonzero(mdot)),mdot_min=float(mdot.min()),mdot_max=float(mdot.max()),
        integrated_mdot_kg_s_m=float(vol@mdot),integrated_source_m2_s=float(source.sum()),
        net_outlet_m2_s=float(outlet),net_sum_m2_s=float(net.sum()),norm_defect_m2_s=float(norm(defect)),
        norm_net=float(norm(net)),norm_source=float(norm(source)),source_outflow_cosine=cos)
    return defect,diagnostics

def test(a):
    assert not a.dest.exists()
    cas=a.case;dat=cas.with_name(cas.name.replace('.cas.h5','.dat.h5'))
    hdr=cas.with_name(cas.name.replace('.cas.h5','.json'))
    info=json.loads(hdr.read_bytes())
    dt=float(info['dt_s'])
    assert info['step']==104 and dt>0.
    A,tmp,meta=load(a.matrix,a.far)
    del tmp
    assert digest(cas)==info['hash']['case']==meta['flow_case_sha256']
    assert digest(dat)==info['hash']['data']==meta['flow_data_sha256']
    meta.update(step_sha256=digest(hdr),dt_s=dt,flux=digest(Path(__file__)),basis=digest(a.basis),
                precision=digest(Path(__file__).with_name('precision.py')),change=digest(Path(__file__).with_name('change.py')),
                parents=digest(a.far/'parents.npz'))
    n=A.shape[0];phase=phase_values(dat,n)
    check=assemble(geometry(cas),*phase)
    for k in ('data','indices','indptr'):assert np.array_equal(getattr(A,k),getattr(check,k))
    del check
    t=clock();rhs,diag=net_flux(cas,dat,n,phase[1],phase[2])
    rhs/=dt
    out=dict(inputs=meta,diagnostics=diag,prepare_rhs_s=clock()-t,records=[],
             rhs_sha256=hashlib.sha256(rhs.tobytes()).hexdigest())
    print('assembled',diag,peak(),flush=True)
    write(a.dest,out)
    del phase
    xs={}
    for method in a.order:
        gc.collect();guard()
        t=clock();cpu=time.process_time()
        M,desc=make(A,a.far,a.basis,method)
        row=dict(method=method,setup_s=clock()-t,setup_cpu=time.process_time()-cpu,description=desc)
        t=clock();cpu=time.process_time()
        x,checks=solve(A,rhs,np.zeros_like(rhs),M)
        row.update(solve_s=clock()-t,solve_cpu=time.process_time()-cpu)
        residual=rhs-A@x
        row.update(checks)
        row.update(peak_MB=peak(),elapsed_s=row['setup_s']+row['solve_s'],max_abs_Pa=float(abs(x).max()),
                   final_max_defect_m2_s=float(dt*abs(residual).max()),final_l2_defect_m2_s=float(dt*np.linalg.norm(residual)))
        out['records'].append(row)
        xs[method]=x
        print(method,row['elapsed_s'],checks['iterations'],checks['raw'],checks['compensated'],peak(),flush=True)
        write(a.dest,out)
        del M
    gap=xs['direct']-xs['sym']
    out.update(delta_max_Pa=float(abs(gap).max()),delta_rms_Pa=float(np.linalg.norm(gap)/np.sqrt(n)),
               delta_rel=float(np.linalg.norm(gap)/np.linalg.norm(xs['sym'])),
               valid=all(r['success'] for r in out['records']))
    if out['valid']:
        times={r['method']:r['elapsed_s'] for r in out['records']}
        out['speed']=times['sym']/times['direct']
    write(a.dest,out)
    if not out['valid']:raise ArithmeticError('true residual criterion missed')
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('matrix',type=Path);ap.add_argument('far',type=Path)
    ap.add_argument('dest',type=Path);ap.add_argument('case',type=Path)
    ap.add_argument('basis',type=Path)
    ap.add_argument('--order',nargs=2,choices=['sym','direct'],default=['sym','direct'])
    test(ap.parse_args())
