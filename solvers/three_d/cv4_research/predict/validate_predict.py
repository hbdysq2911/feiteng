"""Verify saved CV4 predictor rows, fingerprints and causal source forecasts."""
from cv4_predict import *
def check(x,note):
    if not x: raise RuntimeError(note)
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for k in ('server','local','out'): ap.add_argument('--'+k,type=Path,required=True)
    a=ap.parse_args()
    saved=json.loads((a.out/'provenance.json').read_bytes())
    for key,val in saved['inputs'].items():
        p={'script':Path(__file__).with_name('cv4_predict.py'),'server':a.server,'local':a.local/'monitor.csv'}.get(key,a.local/key)
        check(digest(p)==val,f'fingerprint mismatch {key}')
    counts={}
    for kind in ('wall','source','local_source','server'):
        data=rows(a.out/(kind+'_forecasts.csv'))
        counts[kind]=len(data)
        cut,hi=(174,200) if kind in ('wall','local_source') else (189,223)
        keys=set()
        for x in data:
            h,i,j=int(x['h']),int(x['origin_step']),int(x['end_step'])
            keys.add((h,i,x['method']))
            check(cut<=i<j<=hi and h==j-i and h in HORIZONS and abs(float(x['t_end_s'])-float(x['t_origin_s'])-h*DT)<1e-12,'physical timing')
        check(len(keys)==len(data)==(3 if 'source' in kind else 4)*sum(hi-cut-h+1 for h in HORIZONS),'count mismatch')
    rr,t=segment(a.server,126,223)
    # Change all records beyond the forecast origin. No prediction at that origin may change.
    alt=[r.copy() for r in rr]
    for x in alt[64:]:
        x.update(evap='2.2e-5',film='1.2e-5',vapor_m3='2.8e-9',vapor_mass='8.1e-10')
    observed={(int(x['h']),x['method']):float(x['pred_vapor_m3']) for x in rows(a.out/'source_forecasts.csv') if int(x['origin_step'])==189}
    altered={(x['h'],x['method']):x['pred_vapor_m3'] for x in source_integral(alt)[1] if x['origin_step']==189}
    check(len(observed)==12 and observed.keys()==altered.keys(),'wrong number of comparisons')
    delta=max(abs(observed[k]-altered[k]) for k in observed)
    check(delta<1e-23,'future value used by source predictor')
    result={'input_fingerprints':len(saved['inputs']),'checked_windows':counts,'perturbed_future_forecasts_checked':len(observed),'max_prediction_change_m3':delta,'checker_sha256':digest(Path(__file__)),'status':'PASS'}
    print(json.dumps(result))
    (a.out/'verified.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
