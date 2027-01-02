"""Select a run. The visible accepted head may be newer than its restart pair."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))


def visible_head(meta):
    """Read the publication boundary only. Never recover or move files in a viewer."""
    state = meta.get('progress100')
    if state is None:
        return meta
    head = state['head']
    if not (state['start']['step'] <= meta['step'] <= head['step']
            and state['start']['time_s'] <= meta['time_s'] <= head['time_s']):
        raise ValueError('Invalid start / pair / accepted head')
    return head


def snapshot(d):
    return json.loads((d / 'current.json').read_bytes())


def latest(root):
    runs = (root / 'runs').resolve()
    d = (runs / json.loads((root / 'latest_run.json').read_bytes())['name']).resolve()
    if d.parent != runs:
        raise ValueError('Run outside runs directory')
    return d


def summary(d, meta):
    head = visible_head(meta)
    return (f"{d.name} accepted step {head['step']} age_ms {(head['time_s']-.1)*1.e3:.9f}"
            f" | saved pair step {meta['step']} age_ms {(meta['time_s']-.1)*1.e3:.9f}")


if __name__ == '__main__':
    import msvcrt
    from launch import root, emit, require
    from restore import verified_pair
    with (root / 'run.lock').open('a+b') as fp:
        fp.seek(0)
        msvcrt.locking(fp.fileno(), msvcrt.LK_NBLCK, 1)
        available = []
        for p in sorted((root / 'runs').glob('*/current.json'), reverse=True):
            d = p.parent.resolve()
            try:
                require(d.parent == (root / 'runs').resolve(), 'Run outside runs directory')
                meta = snapshot(d)
                print(len(available) + 1, summary(d, meta))
                available.append((d, meta))
            except (ValueError, KeyError, TypeError, OSError, RuntimeError) as exc:
                print('Skipping', d.name, exc)
        if not available:
            sys.exit('No run with readable current.json')
        k = int(input('Select run number, 0 to cancel: '))
        if not k:
            sys.exit(0)
        require(1 <= k <= len(available), 'Unknown run')
        d, meta = available[k - 1]
        state = meta.get('progress100')
        try:
            verified_pair(d, meta)
        except Exception as exc:
            prior = (state or {}).get('previous')
            if not prior or not state['start']['step'] <= prior['step'] <= meta['step']:
                raise
            verified_pair(d, prior)
            print('Current pair failed verification:', exc, 'Verified fallback step', prior['step'])
        emit(root / 'latest_run.json', dict(name=d.name))
        print('Selected', d)
        if state is None and meta['base'] != 'checkpoints/input':
            print('Legacy run: use Restore_Checkpoint.cmd to fork the verified pair first.')
        else:
            print('Run Server_Resume.cmd or Local_Resume.cmd.')
