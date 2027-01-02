"""Axis8 Fast1. Vectorized CFF audits, with native marking and field reads retained.

One controller per interpreter. Install after importing the case modules.
"""
from pathlib import Path
from functools import wraps
import math
import h5py
import numpy as np


def volumes(mesh):
    """Use the original angular vertex ordering and axisymmetric first moment."""
    live = np.flatnonzero(mesh.live)
    result = np.zeros(len(mesh.live), dtype=np.float64)
    # A hanging face can introduce an extra point. Use unique (cell, vertex)
    # incidences rather than assuming four points or using a bounding box.
    nnode = len(mesh.xy)
    hits = []
    for owner in (mesh.c0, mesh.c1):
        ids = np.flatnonzero(mesh.live_faces & (owner >= 0) & mesh.live[owner])
        hits.append((owner[ids, None].astype(np.int64) * nnode + mesh.edges[ids]).ravel())
    unique = np.unique(np.concatenate(hits))
    cells, vertices = np.divmod(unique, nnode)
    count = np.bincount(cells, minlength=len(result))
    if np.any(count[live] < 3):
        raise ValueError("Active CFF cell has fewer than three vertices")
    offset = np.cumsum(count) - count
    for degree in np.unique(count[live]):
        subset = live[count[live] == degree]
        for start in range(0, len(subset), 16384):
            idx = subset[start:start + 16384]
            points = mesh.xy[vertices[offset[idx, None] + np.arange(degree)]]
            shift = points - points.mean(axis=1, keepdims=True)
            order = np.argsort(np.arctan2(shift[..., 1], shift[..., 0]), axis=1)
            points = points[np.arange(len(idx))[:, None], order]
            origin = points.mean(axis=1)
            local = points - origin[:, None, :]
            following = np.roll(local, -1, axis=1)
            cross = local[..., 0]*following[..., 1] - local[..., 1]*following[..., 0]
            moment = ((local[..., 1]+following[..., 1])*cross).sum(axis=1)/6
            result[idx] = 2*np.pi*np.abs(.5*origin[:, 1]*cross.sum(axis=1)+moment)
    if not np.all(result[live] > 0):
        raise ValueError("Invalid cells")
    return result


def metrics(case):
    """Same material and wall reductions as meshcheck.metrics."""
    import follow_interface as fi
    import meshcheck
    m, T, alpha = meshcheck.fields(case)
    V = volumes(m)
    res = dict(active=int(m.live.sum()), Vg=float(V[m.fluid]@alpha[m.fluid]),
               film_kg=0., area_m2=0., max_delta_m=0.)
    for zone in (84, 138, 111):
        use = (m.zones == zone) & m.live
        res[str(zone)] = dict(mean_K=float((V[use]@T[use])/V[use].sum()),
                              min_K=float(np.min(T[use])), max_K=float(np.max(T[use])))
    for xy, u in fi.film_history(case).values():
        area = math.pi*(xy[:, 1]+xy[:, 3])*np.hypot(xy[:, 0]-xy[:, 2], xy[:, 1]-xy[:, 3])
        res['area_m2'] += float(area.sum())
        res['film_kg'] += float(area@(u[:, 0]*u[:, 22]))
        res['max_delta_m'] = max(res['max_delta_m'], float(np.max(u[:, 0])))
    return res


def film_history(case):
    """Validate CFF spans and read the two protected wall zones only."""
    import follow_interface as fi
    import seed_mesh as sm
    mesh = sm.read_mesh(case)
    slots = fi.FILM_HISTORY
    count = len(mesh.c0)
    walls = {}
    for zone in sm.FILM_WALLS[:2]:
        lo, hi, _ = mesh.faces[zone]
        walls[zone] = np.full((hi-lo, slots.stop-slots.start), np.nan)
    assigned = np.zeros(count, dtype=bool)
    with h5py.File(sm.paired(case), "r") as data:
        group = data[fi.FACE_UDM]
        if not len(group):
            raise ValueError("Empty face history")
        for block in group.values():
            lo, hi = sm.section(block)
            if block.ndim != 2 or block.shape[1] < slots.stop:
                raise RuntimeError("Missing face UDM slots")
            if not 0 <= lo < hi <= count or hi-lo != len(block) or assigned[lo:hi].any():
                raise ValueError("Invalid CFF face storage span")
            assigned[lo:hi] = True
            for zone, dst in walls.items():
                a, b, _ = mesh.faces[zone]
                start, stop = max(a, lo), min(b, hi)
                if start < stop:
                    dst[start-a:stop-a] = block[start-lo:stop-lo, slots]
    result = {}
    for zone, dst in walls.items():
        faces = sm.face_ids(mesh, zone)
        geom = mesh.xy[mesh.edges[faces]]
        swap = ((geom[:, 0, 0] > geom[:, 1, 0]) |
                ((geom[:, 0, 0] == geom[:, 1, 0]) & (geom[:, 0, 1] > geom[:, 1, 1])))
        geom[swap] = geom[swap, ::-1]
        keys = geom.reshape(-1, 4)
        order = np.lexsort(keys[:, ::-1].T)
        values = dst[faces[order] - mesh.faces[zone][0]]
        if not np.isfinite(values).all():
            raise RuntimeError(f"Invalid film history in accepted wall zone {zone}")
        result[zone] = keys[order], values
    return result


def install():
    import seed_mesh as sm
    import follow_interface as fi
    import meshcheck
    if getattr(meshcheck, "_axis8_fast_amr", False):
        return
    original_read = sm.read_mesh
    original_adapt = meshcheck.adapt
    # The native AMR pipeline writes each CFF case to a different path.
    # Reuse only topology (never a field) for repeated reads of the same
    # immutable file during ONE adaptation. No cache spans a solver step.
    cache = {}

    def read_in_adapt(case):
        path = Path(case).resolve()
        info = path.stat()
        key = (path, info.st_ino, info.st_size, info.st_mtime_ns)
        if key not in cache:
            if len(cache) == 3:
                cache.pop(next(iter(cache)))
            cache[key] = original_read(path)
        return cache[key]

    @wraps(original_adapt)
    def adapt(*args, **kw):
        old_sm, old_fi = sm.read_mesh, fi.read_mesh
        sm.read_mesh = fi.read_mesh = read_in_adapt
        try:
            return original_adapt(*args, **kw)
        finally:
            sm.read_mesh, fi.read_mesh = old_sm, old_fi
            cache.clear()

    meshcheck.metrics = metrics
    fi.film_history = film_history
    meshcheck.adapt = adapt
    meshcheck._axis8_fast_amr = True
