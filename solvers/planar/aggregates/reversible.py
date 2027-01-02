"""Round-trip only. The residual store is valid for exactly one frozen state.
This is not a time integrator or an importable Fluent adaption tree.
"""
from pathlib import Path
import argparse, json, time, zlib, hashlib
import h5py
import numpy as np
from far import geometry,read,activate,marker,digest
def encode(z,sel,idx,volume,weight):
    coarse=np.bincount(idx,weight*z)/volume
    coarse[idx[~sel]]=z[~sel]    # bypass numerical changes in singleton means
    base=coarse[idx[sel]]
    detail=np.bitwise_xor(z[sel].view('u8'),base.view('u8'))
    packed=zlib.compress(detail.view('u1').reshape(-1,8).T.copy().tobytes(),1)
    return coarse,packed
def decode(coarse,packed,sel,idx):
    fine=coarse[idx]
    bits=fine.view('u8')
    detail=np.frombuffer(zlib.decompress(packed),dtype='u1').reshape(8,-1).T.copy().view('u8').ravel()
    bits[sel]^=detail
    return fine
def wall_state(data,fc,signature):
    w=np.full((sum(fc[k].stop-fc[k].start for k in (35,38,39)),72),np.nan)
    ids=np.concatenate([np.arange(fc[k].start,fc[k].stop) for k in (35,38,39)])
    for b in data['results/1/phase-1/faces/SV_UDM_I'].values():
        lo,hi=int(b.attrs['minId'][0])-1,int(b.attrs['maxId'][0])
        q=(ids>=lo)&(ids<hi)
        if q.any():w[q]=b[ids[q]-lo]
    assert (w[:,31]==signature).all() and np.isfinite(w).all()
    return w
def trial(prefix,folder):
    spec=json.loads((folder/'check.json').read_bytes())
    cas=Path(str(prefix)+'.cas.h5');dat=Path(str(prefix)+'.dat.h5')
    assert spec['cas']==digest(cas) and spec['dat']==digest(dat)
    assert spec['generator']==digest(Path(__file__).with_name('far.py'))
    out={'generator':digest(Path(__file__)),'check':digest(folder/'check.json')}
    with np.load(folder/'parents.npz') as ground:
        star=ground['star']
        ref=ground['cell_map']
    with h5py.File(cas) as c,h5py.File(dat) as d:
        n,pool,tri,xy,V,x,y,radii,bnd,lower,links,fc,nf=geometry(c)
        nn=len(xy)
        del tri,xy,links
        pitch=spec['pitch']
        signature=72231 if pitch==2 else 72331
        walls=wall_state(d,fc,signature)
        assert hashlib.sha256(walls.tobytes()).hexdigest()==spec['wall_udm_SHA']
        saved_walls=walls.copy()
        assert int(walls[0,48])==spec['step']
        # Immutable original subfaces and children. Every state has the same time and step.
        source={}
        for nm in ['SV_U','SV_V','SV_P','SV_T','SV_VOF']:
            section='phase-3' if nm=='SV_VOF' else 'phase-1'
            source[nm]=read(d[f'results/1/{section}/cells/{nm}'],n)[pool]
        z0=source
        before=np.arange(len(star))
        snapshots=[]
        raw=sum(a.nbytes for a in source.values())
        for case in ('clear','pair','join','rise','exit','clear'):
            t0=time.perf_counter()
            hold=marker(pitch,x,y,radii,case)
            idx,sel=activate(star,hold,nn)
            if case=='clear':assert np.array_equal(idx,ref)
            assert not sel[hold|lower|bnd].any() and not source['SV_VOF'][sel].any()
            volume=np.bincount(idx,V)
            t1=time.perf_counter()
            packed={k:encode(z,sel,idx,volume,V) for k,z in source.items()}
            t2=time.perf_counter()
            coarse_bytes=sum(v[0].nbytes for v in packed.values())
            extra=sum(len(v[1]) for v in packed.values())
            source={k:decode(*v,sel,idx) for k,v in packed.items()}
            t3=time.perf_counter()
            changed={k:int(np.count_nonzero(z.view('u8')!=z0[k].view('u8'))) for k,z in source.items()}
            assert not any(changed.values())
            assert np.array_equal(walls.view('u8'),saved_walls.view('u8'))
            snapshots.append(dict(mask=case,step=spec['step'],time=spec['time_s'],cells=pool.start+len(volume),
                original_pool_bytes=raw,coarse_pool_bytes=coarse_bytes,exact_detail_bytes=extra,changed=changed,
                max_wall_udm_error=float(abs(walls-saved_walls).max()),setup_s=t1-t0,encode_s=t2-t1,decode_s=t3-t2))
        out['cycle']=snapshots
    dest=folder/'roundtrip.json'
    dest.write_text(json.dumps(out,indent=2,allow_nan=False),encoding='utf8')
    print(folder.name,snapshots[0],flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('prefix',type=Path)
    p.add_argument('folder',type=Path)
    a=p.parse_args()
    trial(a.prefix,a.folder)
