"""Pair independent experiments and report all timings. No physical integration."""
import argparse,hashlib,json
from pathlib import Path

def metrics(name,src,rec,build):
    value=lambda *k: next(rec[key] for key in k if key in rec)
    total=build+value('solve_s','seconds')+rec.get('assembly_s',0.)
    obj=dict(name=name,file=src,assembly_s=rec.get('assembly_s',0.),setup_s=build,
             solve_s=value('solve_s','seconds'),elapsed_s=total,iterations=value('iterations','it'),
             true_residual=value('raw','true_residual'),max_Pa=rec['max_Pa'],rms_Pa=rec['rms_Pa'],
             peak_MB=rec['peak_MB'],success=value('success','pass_residual'))
    for k in ('peak_gap_Pa','low_gap_Pa','rhs_s','sha','frame','label'):
        if k in rec:obj[k]=rec[k]
    assert obj['success'] and obj['true_residual']<=2.e-10
    return obj

def compare(x,y):
    if 'sha' in x:assert x['sha']==y['sha'] and x['frame']==y['frame']
    return dict(baseline=x,candidate=y,speed=x['elapsed_s']/y['elapsed_s'],
                max_no_worse=y['max_Pa']<=x['max_Pa'],rms_no_worse=y['rms_Pa']<=x['rms_Pa'])

def summary(r,j):
    hashes={}
    def read(key):
        path=r/('p'+str(j)+key+'.json')
        blob=path.read_bytes();hashes[path.name]=hashlib.sha256(blob).hexdigest()
        return path.name,json.loads(blob)
    name,old=read('old')
    base=metrics('sym-raw',name,old,old['setup_s'])
    def stat(k):
        f,v=read(k)
        assert old['matrix']==v['source']['output_sha256']
        return metrics(k,f,v['first'] if 'first' in v else v['records'][0],v['setup_s'])
    res=dict(pitch_mm=j,rows=old['n'],source_sha256=hashes,
             raw=compare(base,stat('direct-raw')),compensated=compare(stat('sym'),stat('direct')),
             trials=[compare(base,stat(k)) for k in ('a','d','d2')])
    def motion(key):
        f,v=read(key)
        assert old['matrix']==v['inputs']['output_sha256']
        return {row['label']:metrics(key,f,row,row['setup_s']) for row in v['events']}
    sym=motion('motionsym');mg=motion('motionmg')
    assert list(sym)==list(mg)==['gap','neck','drift']
    res['frames']=[compare(sym[k],mg[k]) for k in sym]
    res['frames_speed']=sum(z['elapsed_s'] for z in sym.values())/sum(z['elapsed_s'] for z in mg.values())
    if (r/f'p{j}motionmg-strict-neck.json').is_file():
        res['strict_neck']=compare(sym['neck'],motion('motionmg-strict-neck')['neck'])
    if (r/f'p{j}repeat.json').is_file():
        f,v=read('repeat')
        assert old['matrix']==v['inputs']['output_sha256']
        rows=[metrics(row['label'],f,row,row['setup_s']) for row in v['events']]
        res['reuse']=dict(changed_nnz=v['changed_nnz'],assembly105_s=v['assembly105_s'],complete=len(rows)==4)
        if len(rows)>=2:res['reuse']['same_A']=compare(rows[0],rows[1])
        if len(rows)>=4:res['reuse']['new_A']=compare(rows[3],rows[2])
    return res
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('results',type=Path)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    data=[summary(a.results,j) for j in (2,3)]
    with a.out.open('x',encoding='utf8') as f:json.dump(data,f,indent=2,allow_nan=False)
    for d in data:
        print(d['pitch_mm'], d['raw']['speed'],d['compensated']['speed'],d['frames_speed'])
        for k in d['frames']:
            print(k['baseline']['label'],k['speed'],k['max_no_worse'],k['rms_no_worse'])
        for k in ('same_A','new_A'):
            if k in d.get('reuse',{}):
                p=d['reuse'][k]
                print(k,p['speed'],p['max_no_worse'],p['rms_no_worse'])
