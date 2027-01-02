"""Build the timeline up to one accepted head, without modifying solver state."""
import sys
import os
import json
from pathlib import Path

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root))
from select_run import latest, snapshot, visible_head


def build(d, steps=None):
    # Offline merged histories may supply an explicit list without a manifest.
    if (d / 'current.json').exists():
        meta = snapshot(d)
        limit = visible_head(meta)['step']
        start = (meta.get('progress100') or {}).get('start', {}).get('step', -1)
    elif steps is not None:
        start, limit = -1, sys.maxsize
    else:
        raise RuntimeError('No published current.json')
    files = {int(p.stem): p.name for p in (d / 'frames').glob('*.png')
             if p.stem.isdigit() and start < int(p.stem) <= limit}
    if not files:
        raise RuntimeError('No accepted frame yet.')
    if steps is None:
        paths = sorted(p for p in (d / 'stats').glob('*.json')
                       if p.stem.isdigit() and start < int(p.stem) <= limit)
        def rows():
            for p in paths:
                row = json.loads(p.read_bytes())
                if row['step'] != int(p.stem):
                    raise ValueError('Mismatched statistic ' + p.name)
                yield row
        count, steps = len(paths), rows()
    else:
        steps = [row for row in steps if start < row['step'] <= limit]
        count = len(steps)
    names = ['step', 'age_ms', 'dt_s', 'iterations', 'continuity', 'pmax_Pa', 'vapor_m3',
             'pit_outside_m3', 'film', 'delta_max_m', 'Tw38_K', 'Tw39_K', 'Tw35_K']
    every = max(1, count // 2000)
    points, frames = [], []
    for i, row in enumerate(steps):
        k = row['step']
        if k in files:
            frames.append((k, files[k]))
        if i % every == 0 or k in files or i == count - 1:
            points.append([row[name] for name in names])
    if not frames:
        raise RuntimeError('No matching accepted statistics and frames yet.')
    html = (root / 'review_template.html').read_text('utf8')
    html = html.replace('/*RUN_DATA*/', json.dumps(dict(x=points, frames=frames), allow_nan=False))
    p = d / 'review.html'
    p.write_text(html, encoding='utf8')
    return p


if __name__ == '__main__':
    p = build(latest(root))
    print(p)
    os.startfile(str(p))
