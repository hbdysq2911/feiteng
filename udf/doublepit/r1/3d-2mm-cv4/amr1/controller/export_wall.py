"""Export a published wall time even if no full case/data pair is due at that step."""
import sys
import csv
import json
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from select_run import latest, snapshot, visible_head


def dump(d, k=None):
    meta = snapshot(d)
    head = visible_head(meta)
    start = (meta.get('progress100') or {}).get('start', {}).get('step', -1)
    if k is None:
        k = head['step']
    if not start < k <= head['step']:
        raise ValueError('Step not accepted in this branch')
    tag = f'{k:08d}'
    stats = d / 'stats' / (tag + '.json')
    if not stats.is_file():
        raise ValueError('No published wall data at that step. A seed has no new rows.')
    row = json.loads(stats.read_bytes())
    with np.load(d / 'wall' / (tag + '.npz'), allow_pickle=False) as z:
        data = z['udm20_48'].T.copy()
        g, step, t = str(z['grid']), int(z['step']), float(z['time_s'])
    if not (data.shape == (30484, 29) and np.isfinite(data).all()
            and k == step == row['step'] and g == row['grid'] and Path(g).name == g
            and abs(t - row['time_s']) < 1.e-12
            and (k != head['step'] or abs(t - head['time_s']) < 1.e-12)
            and (data[:, 11] == 73224).all() and (data[:, -1] == k).all()
            and np.max(abs(data[:, 4] - t)) < 1.e-12):
        raise ValueError('Stale wall history or grid')
    with np.load(d / 'grids' / (g + '.npz'), allow_pickle=False) as m:
        a = np.column_stack((m['wall_zone'], m['wall_id'] + 1, m['wall_xyz_m'], m['area_m2'], data))
    columns=['zone','CFF_face_1based','x_m','y_m','z_m','area_m2','delta_m','alpha_v','state','birth_s','time_s','wet_count','generation','delta0_m','sweep_count','last_sweep_s','stats_s','signature','evap_cum_kg','udm33','rewet_count','qfilm_W_m2','Tw_K','front_m_s','Rm_m','Ca','reject','udm41','rho_l','udm43','udm44','predicted','end_reason','seed_s','step']
    if a.shape[1] != len(columns):
        raise ValueError('Wall column mismatch')
    dest = d / ('wall_' + tag + '.csv')
    with dest.open('w', encoding='utf-8-sig', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(columns)
        writer.writerows(a)
    return dest


if __name__ == '__main__':
    d = latest(Path(__file__).resolve().parent)
    k = visible_head(snapshot(d))['step']
    step = input('Fluent step (Enter = ' + str(k) + '): ').strip()
    print(dump(d, int(step or k)))
