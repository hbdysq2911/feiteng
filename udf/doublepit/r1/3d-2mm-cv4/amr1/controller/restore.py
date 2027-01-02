"""Fork a verified full Fluent pair, keeping the source branch and its tail intact."""
import math
import msvcrt
import sys
import time
import uuid
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from launch import root, verify, read, emit, dirs, seed, require, write_event
from select_run import latest, snapshot, summary


def verified_pair(d, m):
    base = (d / m['base']).resolve()
    require(base.is_relative_to(d.resolve()), 'Checkpoint outside run')
    require(math.isfinite(m['dt_s']) and m['dt_s'] > 0, 'Invalid checkpoint dt')
    return verify(d, m)


def choices(d):
    """Only pair metadata can be used to branch. The head may lack case/data."""
    current = snapshot(d)
    state = current.get('progress100') or {}
    first = state.get('start', {}).get('step', 0)
    candidates = [current, state.get('previous'), d / 'previous.json',
                  *sorted((d / 'checkpoints').glob('step*.json'), reverse=True)]
    unique = {}
    for item in candidates:
        if item is None or (isinstance(item, Path) and not item.is_file()):
            continue
        try:
            raw = read(item) if isinstance(item, Path) else item
            m = {k: raw[k] for k in ('base', 'step', 'time_s', 'dt_s', 'hash')}
            if raw.get('amr_done'):m['amr_done']=True
            if not first <= m['step'] <= current['step']:
                continue
            key = (m['step'], m['hash']['case'], m['hash']['data'])
            if key in unique:
                continue
            verified_pair(d, m)
            unique[key] = m
        except Exception as exc:
            print('Skipping invalid checkpoint', item if isinstance(item, Path)
                  else str(item.get('base', '?')) if isinstance(item, dict) else '?', exc)
    return sorted(unique.values(), key=lambda x: x['step'], reverse=True)


def branch(d, m):
    src = verified_pair(d, m)
    dst = d.parent / (time.strftime('%Y%m%d_%H%M%S') + '_branch_' + uuid.uuid4().hex[:6])
    dirs(dst)
    new = seed(dst, src, m['dt_s'])
    require(new['hash'] == m['hash'] and new['step'] == m['step'], 'Branch copy mismatch')
    if m.get('amr_done'):
        new['amr_done']=True
        emit(dst / 'current.json',new)
    emit(dst / 'parent.json', dict(run=d.name, parent_step=m['step'], hash=m['hash']))
    write_event(dst, 'branch', run=d.name, parent_step=m['step'])
    emit(d.parent.parent / 'latest_run.json', dict(name=dst.name))
    return dst


if __name__ == '__main__':
    with (root / 'run.lock').open('a+b') as fp:
        fp.seek(0)
        msvcrt.locking(fp.fileno(), msvcrt.LK_NBLCK, 1)
        d = latest(root)
        print(summary(d, snapshot(d)))
        print('Checking full case/data pairs. A fork starts at the selected pair without replay.')
        opts = choices(d)
        for k, x in enumerate(opts, 1):
            print(k, 'step', x['step'], 'age_ms', round((x['time_s']-.1)*1000, 9), x['base'],'post-AMR' if x.get('amr_done') else '')
        if not opts:
            sys.exit('No verified checkpoint in this run.')
        n = int(input('Fork accepted checkpoint number, 0 to cancel: '))
        if not n:
            sys.exit(0)
        require(1 <= n <= len(opts), 'Unknown checkpoint')
        print('Created', branch(d, opts[n - 1]), 'Use Server_Resume.cmd or Local_Resume.cmd next.')
