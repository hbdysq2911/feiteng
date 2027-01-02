"""Read the published trajectory without touching Fluent or acquiring the run lock."""
import sys,json,shutil
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from select_run import latest,snapshot,visible_head

def show(d):
    c=snapshot(d);head=visible_head(c)
    start=c.get('progress100',{}).get('start',c)
    k=head['step'];checks=[];ok=[];failed=[]
    print('AMR1 |',d)
    print('Accepted %d | age %.9f ms | restart pair %d | free disk %.1f GB'%
          (k,(head['time_s']-.1)*1000,c['step'],shutil.disk_usage(d).free/1e9))
    path=d/'events.jsonl'
    if path.exists():
        with path.open(encoding='utf8') as inp:
            for x in inp:
                if not x.endswith('\n'):continue
                row=json.loads(x)
                records=dict(amr_check=checks,amr_ok=ok,amr_failed=failed).get(row['event'])
                if records is not None:records.append(row)
    print('Checks',len(checks),'| refine',sum(t['mode']=='refine' for t in ok),
          '| coarsen',sum(t['mode']=='coarsen' for t in ok),'| errors',len(failed))
    if checks:
        z=checks[-1]
        print('Last pre-change check',z['step'],'| front max um',z.get('max_front_um'),
              '| exterior front above target',z.get('oversize_front'),
              '| oversized protected cells near mouths',z.get('protected_oversize'))
    if ok:
        z=ok[-1]
        print('Last change at',z['step'],z['mode'],z['old_cells'],'->',z['new_cells'],
              '| full change %.2f s | max film-history difference'%z['elapsed_s'],z['history_absmax'])
    if failed:print('Last AMR error at',failed[-1]['step'],failed[-1]['reason'][:400])
    seq=[json.loads((d/'stats'/('%08d.json'%j)).read_bytes()) for j in range(max(k-99,start['step']+1),k+1)]
    if seq:
        print('Last recorded mesh',seq[-1]['active_cells'],'cells, max level',seq[-1]['amr_level'])
        print('Latest %d accepted steps | %.5f us | AMR %.2f s | solver %.2f s | cycles %.2f s' %
              (len(seq),sum(t['dt_s'] for t in seq)*1e6,sum(t['amr_s'] for t in seq),
               sum(t['solve_s'] for t in seq),sum(t['cycle_s'] for t in seq)))
        print('Cycle totals exclude failed attempts, session startup and replay.')
if __name__=='__main__':show(latest(Path(__file__).resolve().parent))

