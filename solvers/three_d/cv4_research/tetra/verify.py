"""Read-only, low-memory CV4 check of source records and a pressure submatrix."""
import os
os.environ['NUMBA_DISABLE_JIT'] = '1'
import argparse
import contextlib
import io
import json
import math
from pathlib import Path
from statistics import median
import cv4_frozen as cv
from cv4_frozen import np, h5py, sla, digest, check


def benchmark_checks(archive, manifest):
    result = json.loads(archive.read_bytes())
    check(result['pair'] == manifest, 'wrong run or step')
    check(result['script_sha256'] == digest(cv.__file__), 'benchmark source changed')
    check(result['rtol'] <= 1e-11 and result['matrix_diff_nnz'] == 0, 'tolerance or matrix')
    check(len(result['runs']) >= 3 and len(result['assembly']) == 7, 'incomplete timing')
    for pair in result['runs']:
        check(set(pair) == {'amg', 'diag'}, 'missing comparison')
        for row in pair.values():
            check(row['status'] == 0 and 0 <= row['residual'] <= result['rtol'], 'true residual')
            check(0 <= row['rel_L2_P'] < 1e-9 and row['solve_s'] > 0, 'error or elapsed')
    a = median(u['ref'] for u in result['assembly'])
    b = median(u['cache'] for u in result['assembly'])
    d = median(u['diag']['solve_s'] for u in result['runs'])
    m = median(u['amg']['solve_s'] for u in result['runs'])
    return dict(assembly_ratio=a/b, solver_ratio=d/m,
                paired_solver_ratio_median=median(u['diag']['solve_s']/u['amg']['solve_s']
                                                  for u in result['runs']),
                ratio_with_setup=(d+result['setup_diag_s'])/(m+result['setup_amg_s']))


def source_check(data, metadata, stats, volume):
    # Compute from stored reference vapor density rather than the analytic lookup.
    active = []
    count = 0
    l2_diff = l2_ref = 0.
    total = []
    for ds in data['SV_UDM_I'].values():
        start = cv.span(ds).start
        if start < 155565:
            continue
        for off in range(0, len(ds), 4096):
            chunk = ds[off:off+4096, :]
            count += len(chunk)
            ts, rv = chunk[:, 42], chunk[:, 45]
            check(np.max(abs(chunk[:, 40]-metadata['time_s'])) < 1e-12, 'clock')
            check(np.all(chunk[:, 26] == chunk[:, 27]) and np.all(chunk[:, 29] == 0), 'changed source')
            active.extend(start+off+np.flatnonzero(chunk[:, 65] > 0))
            k = 2*.0345/(2-.0345)*rv*2256400/np.sqrt(2*math.pi*461.5228083*ts**3)
            mass = k*(chunk[:, 66]-ts)*chunk[:, 65]
            l2_diff += np.sum((mass-chunk[:, 27])**2)
            l2_ref += np.sum(chunk[:, 27]**2)
            total.append(float(np.maximum(mass, 0) @ volume[start+off:start+off+len(chunk)]))
    check(count == 185506 and len(active) == stats['patches'], 'incomplete source set')
    rate = math.fsum(total)
    err = math.sqrt(l2_diff/l2_ref)
    check(err < 1e-10 and math.isclose(rate, stats['evap'], rel_tol=1e-10), 'source mismatch')
    return dict(nfluid=count, nactive=len(active), evap_kg_s=rate, source_rel_L2=err), np.array(active)


def submatrix(case, centers, rho, p, active):
    # 768 actual interface cells. Exterior connections contribute to the diagonal
    # of the principal submatrix. This is a unit test, not a second CFD domain.
    n = 768
    sel = np.sort(active)[:n]
    check(len(sel) == n, 'insufficient cut cells')
    local = np.full(len(centers), -1, np.int32)
    local[sel] = np.arange(n)
    faces = case['meshes/1/faces']
    fz = cv.zones(faces['zoneTopology'])
    nf = max(v.stop for v in fz.values())
    c0, c1 = [cv.read(faces[name], nf, dtype=np.int32, fill=0)-1 for name in ('c0','c1')]
    cut = np.flatnonzero((c0 >= 155565) & (c1 >= 155565) & ((local[c0] >= 0) | (local[c1] >= 0)))
    check((local[c0[fz[40]]] < 0).all(), 'selected outlet cell')
    pos = np.full((len(cut), 3), -1, np.int32)
    for part in faces['nodes'].values():
        block = cv.span(part)
        belongs = (cut >= block.start) & (cut < block.stop)
        if not np.any(belongs):
            continue
        check((part['nnodes'][:] == 3).all(), 'triangle expected')
        pos[belongs] = part['nodes'][:].reshape(-1, 3)[cut[belongs]-block.start]-1
    check(np.all(pos >= 0), 'face nodes')
    xyz = cv.read(case['meshes/1/nodes/coords'],
                  int(max(case['meshes/1/nodes/zoneTopology/maxId'][:])),3)[pos]
    # Independent geometric calculation using one face vertex as origin.
    normal = np.cross(xyz[:, 1]-xyz[:, 0], xyz[:, 2]-xyz[:, 0])
    area = np.linalg.norm(normal,axis=1)*.5
    normal /= 2*area[:,None]
    ii, jj = c0[cut], c1[cut]
    def weight(ids):
        return np.abs(np.sum(normal*(centers[ids]-xyz[:,0]),axis=1))/area
    dl,dr = weight(ii), weight(jj)
    conductance = 1./(rho[ii]*dl + rho[jj]*dr)
    ll,rr = local[ii],local[jj]
    inner = (ll >= 0) & (rr >= 0)
    ib = np.maximum(ll,rr)[~inner]
    i,j = ll[inner],rr[inner]
    db = 1./(rho[sel[ib]]*conductance[~inner])
    mesh = i,j,ib,dl[inner],dr[inner],db
    q = np.zeros(n)
    for left,right,k in zip(ll,rr,conductance):
        dp = (p[sel[left]] if left>=0 else 0.) - (p[sel[right]] if right>=0 else 0.)
        if left>=0:
            q[left] += k*dp
        if right>=0:
            q[right] -= k*dp
    plan = cv.prepare(mesh,n)
    A = cv.assemble(mesh,rho[sel],plan)
    ref = cv.assemble_ref(mesh,rho[sel])
    check((A-ref).nnz == 0 and (A-A.T).nnz == 0, 'assembly')
    ko = 1./(db*rho[sel[ib]])
    L = sla.LinearOperator(A.shape,matvec=lambda x:
        cv.face_product(A.data,plan[0],i,j,ib,ko,x),dtype=np.float64)
    diff = np.linalg.norm(L@p[sel]-q)/np.linalg.norm(q)
    check(diff < 1e-12, 'edge sum mismatch')
    M,sizes = cv.precondition(A)
    with contextlib.redirect_stdout(io.StringIO()):
        sol = cv.solve(L,q,p[sel],M,1e-11)
    check(sol['status']==0 and sol['residual']<=1e-11 and sol['rel_L2_P']<1e-9,'AGG-PCG')
    return dict(principal_rows=n, inner_faces=len(i), cut_edges=len(ib),
                operator_rel_l2=float(diff), levels=sizes, iterations=sol['iterations'],
                true_residual=sol['residual'], pressure_rel_l2=sol['rel_L2_P'])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('manifest',type=Path)
    parser.add_argument('benchmark',type=Path)
    args = parser.parse_args()
    meta = json.loads(args.manifest.read_bytes())
    summary = {'timing_audit':benchmark_checks(args.benchmark,meta)}
    run = args.manifest.parent.parent
    base = run/meta['base']
    cas,dat = base.with_suffix('.cas.h5'),base.with_suffix('.dat.h5')
    check(digest(cas)==meta['hash']['case'] and digest(dat)==meta['hash']['data'],'archive changed')
    step = meta['step']
    statsfile = run/'stats'/f'{step:08d}.json'
    stats = json.loads(statsfile.read_bytes())
    gridfile = run/'grids'/(stats['grid']+'.npz')
    check(step==stats['step'] and abs(meta['time_s']-stats['time_s'])<1e-12,'clock')
    with np.load(gridfile,allow_pickle=False) as g:
        volume = g['volume']
        centers = g['x_m']
        check(len(volume)==341071 and np.all(g['zone'][:155565]==125),'grid')
    with h5py.File(dat,'r') as f,h5py.File(cas,'r') as casfile:
        cell = f['results/1/phase-1/cells']
        summary['source'], active = source_check(cell,meta,stats,volume)
        summary['pressure'] = submatrix(casfile,centers,cv.read(cell['SV_DENSITY'],len(volume)),
                                        cv.read(cell['SV_P'],len(volume)),active)
    summary['sha256'] = {f.name:digest(f) for f in [args.manifest,gridfile,statsfile,args.benchmark,Path(__file__)]}
    summary['peak_rss_MB'] = getattr(cv.proc.memory_info(),'peak_wset',0)/1.e6
    summary['ok'] = True
    print(json.dumps(summary,indent=2))

if __name__ == '__main__':
    main()
