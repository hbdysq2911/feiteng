"""Re-read the two mesh files independently of generation. No Fluent session needed."""
import argparse
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions are required. Run without -O.")

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gridcraft import Z, decode, partition, quality, np


def sorted_ids(t):
    return np.sort(t, axis=1)


def check(old, new):
    before, X, original, oldzones = decode(old)
    after, Y, newtri, zones = decode(new)
    assert before["sha256"] == after["parent_grid_sha256"]
    assert before["pitch_mm"] == after["pitch_mm"]
    assert before["BREP"] == after["BREP"]
    assert {k:v[:3] for k,v in oldzones.items()} == {k:v[:3] for k,v in zones.items()}
    keep, seam = partition(X, original, oldzones, 0.90, before["pitch_mm"])
    n = int(keep.sum())
    assert n == after["retained"]
    assert np.array_equal(X[sorted_ids(original[keep])], Y[sorted_ids(newtri[:n])])
    assert Y[newtri[n:],1].min() > 0.80e-3
    for name, (_, _, _, f) in oldzones.items():
        if name not in ("interior:liuti", "side_left", "side_right", "outlet"):
            assert np.array_equal(X[f[:,:2]], Y[zones[name][3][:,:2]]), name
    for name in Z:
        if name != "liuti":
            assert before["counts"][name] == after["counts"][name]
    # Check the actual mesh for unmatched edges or duplicate edges and verify
    # both endpoint references of each face against both incident triangles.
    edges = []
    for name, (_, _, _, f) in zones.items():
        edges.append(sorted_ids(f[:,:2]))
        for j in (2, 3):
            ids = f[:,j]
            valid = ids >= 0
            cells = newtri[ids[valid]]
            for k in (0, 1):
                assert (cells == f[valid,k,None]).any(axis=1).all(), (name, j, k)
    edges = np.vstack(edges)
    codes = edges[:,0].astype("i8") * len(Y) + edges[:,1]
    assert np.unique(codes).size == len(edges)
    assert len(Y) - len(edges) + len(newtri) == 1
    rebuilt, cellzones = quality(before, Y, newtri, {k:v[3] for k,v in zones.items()},
                                seam, keep, X, after["far_size_mm"], after["cut_mm"])
    assert after["counts"] == rebuilt["counts"]
    for field in ("wall_faces", "min_normal_projection", "min_cell", "wall_min_cos"):
        assert abs(after[field] - rebuilt[field]) < 1e-12
    with np.load(new / "cells.npz", allow_pickle=False) as cache:
        assert np.array_equal(cache["zones"], cellzones)
        a = np.sort(cache["tri"].view("V8").reshape(-1,3), axis=1)
        b = np.sort((Y[newtri]*1e3).astype("f4").view("V8").reshape(-1,3), axis=1)
        assert np.array_equal(a,b)
    print("PASS", before["pitch_mm"], "mm", len(original), "->", len(newtri),
          "triangles; retained", n, "walls", rebuilt["wall_faces"],
          "minimum normal projection", rebuilt["min_normal_projection"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    args = parser.parse_args()
    check(args.baseline, args.candidate)
