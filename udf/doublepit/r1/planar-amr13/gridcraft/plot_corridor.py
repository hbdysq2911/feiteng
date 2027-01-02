"""Generate a single offline comparison from two measured mesh-marker replays.
Usage: python -B plot_corridor.py <project> <new-file.html>
Project inputs: runs/stage13/path{2,3}/cells.npz, validation/stage13/{guard,corridor}{2,3}.json,
validation/stage13/track13_short.py and src/stage13/{corridor13,track13}.py.
"""
from pathlib import Path
import argparse
import base64
import hashlib
import importlib.util
import json
import os
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
sys.dont_write_bytecode = True
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np


def load_policy(source):
    spec = importlib.util.spec_from_file_location(source.stem, source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.envelope


def encode(a):
    return base64.b64encode(np.ascontiguousarray(a)).decode("ascii")


def case(project, pitch, hashes):
    src, run, val = [project / name / "stage13" for name in ("src", "runs", "validation")]
    mesh = run / ("path%d" % pitch) / "cells.npz"
    with np.load(mesh, allow_pickle=False) as data:
        n = len(data["zones"])
        t = data["tri"][data["zones"] == 206].astype(float)
    center = t.mean(1)
    x,y = center.T
    rho = np.linalg.norm(t - center[:,None,:], axis=2).max(1)
    base = y > .94
    display = base & (abs(x) < 4.95)
    result = {"tri": encode(t[display].astype("<f4")), "base": n}
    policies = {"corridor": val / "track13_short.py", "guard": src / "track13.py"}
    files = [mesh, src / "corridor13.py", *policies.values()]
    for mode, path in policies.items():
        datafile = val / f"{mode}{pitch}.json"
        files.append(datafile)
        envelope = load_policy(path)
        stats = json.loads(datafile.read_bytes())
        runs = result[mode] = {}
        for run in stats:
            old = selected = np.zeros(len(y), bool)
            frames = []
            for row in run["frames"]:
                circles = row["disks"]
                d = np.min([np.hypot(x-cx, y-cy) - radius for cx,cy,radius in circles], axis=0)
                gas = d <= rho
                guard = base & (d <= rho + .15)
                bridge = np.zeros_like(gas)
                if len(circles) == 2:
                    left, right = circles
                    bridge = base & (x >= left[0]) & (x <= right[0]) & (abs(y - left[1]) < .12)
                need = old | gas
                want, hold = envelope(x, y, x[need], y[need], pitch)
                nxt = base & (want | (selected & hold))
                missing = base & ~selected
                red, orange, violet = gas & missing, guard & missing, bridge & missing
                assert row["miss_contact"] == red.sum() and row["miss_guard"] == orange.sum()
                assert row["miss_bridge"] == violet.sum()
                assert row["after"] == ((guard | bridge) & ~nxt).sum()
                assert row["cells"] == n + 3 * nxt.sum()
                assert row["enter"] == (nxt & ~selected).sum() and row["leave"] == (selected & ~nxt).sum()
                assert not (nxt & ~display).any()
                if "bounds" in row:
                    # Compare every recorded 0.1 mm horizontal extent as well as the counts.
                    strips = np.floor(y[nxt] * 10).astype("i4")
                    xx = x[nxt]
                    checked = [[k, xx[strips == k].min(), xx[strips == k].max()] for k in np.unique(strips)]
                    np.testing.assert_allclose(checked, row["bounds"], atol=1.e-10, rtol=0.)
                    assert row["key"] == len(frames)
                    def packed(mask):
                        assert not (mask & ~display).any()
                        return encode(np.packbits(mask[display], bitorder="little"))
                    def indices(mask):
                        assert not (mask & ~display).any()
                        return np.flatnonzero(mask[display]).tolist()
                    frame = {k:v for k,v in row.items() if k != "bounds"}
                    frame.update(before=packed(selected), current=packed(nxt),
                                 red=indices(red), amber=indices(orange & ~red),
                                 violet=indices(violet & ~orange & ~red))
                    frames.append(frame)
                old, selected = gas, nxt
            assert len(frames) == 8 and len(run["frames"]) == 8 * run["sub"] + 1
            assert all(max(row[k] for row in run["frames"]) == v for k,v in run["summary"].items())
            runs[run["sub"]] = dict(frames=frames, peaks=run["summary"], median=run["median_mark_ms"])
            print(pitch, mode, run["sub"], run["summary"], flush=True)
    for f in files:
        hashes[f.relative_to(project).as_posix()] = hashlib.sha256(f.read_bytes()).hexdigest()
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("output", type=Path)
    arg = parser.parse_args()
    hashes = {}
    data = {pitch:case(arg.project, pitch, hashes) for pitch in (2,3)}
    page = Path(__file__).with_name("corridor_template.html").read_text(encoding="utf8")
    page = page.replace("##DATA##", json.dumps(data, separators=(",",":")))
    page = page.replace("##HASHES##", json.dumps(hashes, indent=2))
    with arg.output.open("x", encoding="utf8") as f:
        f.write(page)
    print("HTML OK", arg.output.name, arg.output.stat().st_size)


if __name__ == "__main__":
    main()
