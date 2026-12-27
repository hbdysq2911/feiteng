"""Follow the dominant vapor body using accepted Fluent CFF states.

A solver changes topology only between accepted physical steps. The next
Calculate operation must wait for history verification and UDF resume.
"""
from pathlib import Path

import h5py
import numpy as np

from portable_case import clock
from run_portable import PREFIX, demand
from seed_mesh import (
    FILM_WALLS, PIT, PLATFORM, POOL, dense, expand, face_ids, level_counts,
    native_clock, paired, polygons, read_alpha, read_mesh, refine_interface,
    report, revolved_volume, same_clock, snapshot, wall_protection,
)

FACE_UDM = "results/1/phase-1/faces/SV_UDM_I"
MIXTURE_CELLS = "results/1/phase-1/cells"
FILM_HISTORY = slice(20, 49)
PHASE_CUTOFF = 0.5


def active_fluid_faces(mesh):
    fluid = mesh.fluid
    return np.flatnonzero(
        mesh.live_faces & (mesh.c1 >= 0) & fluid[mesh.c0] & fluid[mesh.c1]
    )


def component_labels(n, first, second):
    parent = list(range(n))
    weight = [1] * n

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, j in zip(first.tolist(), second.tolist(), strict=True):
        a, b = root(i), root(j)
        if a == b:
            continue
        if weight[a] < weight[b]:
            a, b = b, a
        parent[b] = a
        weight[a] += weight[b]
    return np.fromiter((root(i) for i in range(n)), count=n, dtype=np.intp)


def dominant_body(mesh, alpha, left, right):
    """Use physical ring volume to identify the largest resolved vapor body."""
    core = mesh.fluid & (alpha >= PHASE_CUTOFF)
    ids = np.flatnonzero(core)
    if not ids.size:
        return core, 0.0
    adjacent = core[left] & core[right]
    if not adjacent.any():
        labels = np.arange(ids.size)
    else:
        index = np.zeros(len(core), dtype=np.intp)
        index[ids] = np.arange(ids.size)
        labels = component_labels(len(ids), index[left[adjacent]], index[right[adjacent]])
    if np.all(labels == labels[0]):
        # Skip polygon reconstruction on the usual connected-bubble path.
        # Only the dominance test needs exact volume when two or more cores compete.
        return core, None

    volumes = np.zeros(len(core))
    for cell, points in polygons(mesh, core):
        volumes[cell] = alpha[cell] * revolved_volume(points)
    by_label = np.bincount(labels, weights=volumes[ids])
    winner = int(np.argmax(by_label))
    chosen = np.zeros_like(core)
    chosen[ids[labels == winner]] = True
    return chosen, float(by_label[winner])


def interface_faces(mesh, alpha):
    faces = active_fluid_faces(mesh)
    left, right = mesh.c0[faces], mesh.c1[faces]
    body, volume = dominant_body(mesh, alpha, left, right)
    liquid = mesh.fluid & (alpha < PHASE_CUTOFF)
    anchors = np.unique(mesh.c0[face_ids(mesh, 42)])
    anchors = anchors[liquid[anchors]]
    bulk = np.zeros_like(liquid)
    if anchors.size:
        ids = np.flatnonzero(liquid)
        adjacent = liquid[left] & liquid[right]
        index = np.full(len(liquid), -1, dtype=np.intp)
        index[ids] = np.arange(ids.size)
        labels = component_labels(len(ids), index[left[adjacent]], index[right[adjacent]])
        bulk[ids] = np.isin(labels, labels[index[anchors]])
    crosses = (body[left] & bulk[right]) | (bulk[left] & body[right])
    band = np.zeros_like(liquid)
    band[left[crosses]] = band[right[crosses]] = True
    return body, volume, band, faces[crosses]

def select_interface(mesh, alpha):
    """Match the selector interface used by seed_mesh.refine_interface."""
    _, _, band, faces = interface_faces(mesh, alpha)
    return band, mesh.c0[faces], mesh.c1[faces]


def gas_cap_geometry(mesh, fluid_faces):
    wall = face_ids(mesh, PLATFORM)
    platform = mesh.xy[mesh.edges[wall], 0]
    lip_x = float(np.median(platform))
    a, b = mesh.zones[mesh.c0[fluid_faces]], mesh.zones[mesh.c1[fluid_faces]]
    aperture = fluid_faces[((a == PIT) & (b == POOL)) | ((a == POOL) & (b == PIT))]
    if not aperture.size:
        raise RuntimeError("Expected one interior aperture connecting the axisymmetric pit and pool")
    lip_r = float(mesh.xy[mesh.edges[aperture], 1].max())
    return lip_x, lip_r


def face_coverage(selected, high_enough):
    count = int(np.count_nonzero(selected))
    at_target = int(np.count_nonzero(selected & high_enough))
    return {
        "crossing_faces": count,
        "both_at_target": at_target,
        "coverage_fraction": at_target / count if count else None,
    }


def measure_interface(case, *, levels=2, buffer_layers=2, protect_pit=False):
    """Read an accepted CFF and report refinement work and regional coverage."""
    if levels not in (2, 3) or not 0 <= buffer_layers <= 8:
        raise ValueError("Use two or three levels and zero to eight buffer layers")
    mesh = read_mesh(case)
    alpha = read_alpha(case, mesh)
    body, compare_volume, interface, crosses = interface_faces(mesh, alpha)
    protected = wall_protection(mesh)
    if protect_pit:
        protected |= mesh.fluid & (mesh.zones == PIT)
    target_region = expand(interface, mesh.fluid_edges, buffer_layers)
    eligible = target_region & mesh.fluid & (mesh.levels < levels)
    candidates = int(np.count_nonzero(eligible & ~protected))
    left, right = mesh.c0[crosses], mesh.c1[crosses]
    mid = mesh.xy[mesh.edges[crosses]].mean(axis=1)
    lip_x, lip_r = gas_cap_geometry(mesh, active_fluid_faces(mesh))
    outside = mid[:, 0] >= lip_x - 1e-10
    if mid.size:
        top_x = float(mid[:, 0].max())
        outer_radius = float(mid[:, 1].max())
    else:
        top_x = outer_radius = None
    top = outside & (mid[:, 0] >= top_x - .00030) if mid.size else outside
    foot = outside & (mid[:, 0] <= lip_x + .00015) & (mid[:, 1] >= lip_r - 1e-10)
    target = (mesh.levels[left] >= levels) & (mesh.levels[right] >= levels)
    blocked = ((protected[left] & (mesh.levels[left] < levels))
               | (protected[right] & (mesh.levels[right] < levels)))
    speeds = np.zeros(len(crosses) * 2)
    if mid.size:
        cells = np.r_[left, right]
        with h5py.File(paired(case), "r") as data:
            mix = data[MIXTURE_CELLS]
            ux = dense(mix["SV_U"], len(mesh.zones)).ravel()
            ur = dense(mix["SV_V"], len(mesh.zones)).ravel()
        speeds = np.hypot(ux[cells], ur[cells])
        if not np.isfinite(speeds).all():
            raise RuntimeError("Nonfinite velocity in accepted interface cells")
    return {
        "has_interface": bool(interface.any()),
        "dominant_vapor_cells": int(np.count_nonzero(body)),
        "dominant_bubble_touches_pit": bool(np.any(body & (mesh.zones == PIT))),
        "dominant_ranked_volume_m3": compare_volume,
        "active_cells": int(np.count_nonzero(mesh.live)),
        "fluid_active_levels": level_counts(mesh, mesh.fluid),
        "target_level": levels,
        "buffer_layers": buffer_layers,
        "protect_pit": protect_pit,
        "candidate_cells": candidates,
        "candidate_interface_cells": int(np.count_nonzero(eligible & ~protected & interface)),
        "under_target_on_protected_cells": int(np.count_nonzero(eligible & protected & interface)),
        "coverage": {
            "all": face_coverage(np.ones(len(crosses), dtype=bool), target),
            "outside": face_coverage(outside, target),
            "top": face_coverage(top, target),
            "foot": face_coverage(foot, target),
            "refinable": face_coverage(~blocked, target),
        },
        "top_axial_from_lip_m": top_x - lip_x if top_x is not None else None,
        "outer_radius_m": outer_radius,
        "interface_speed_p95_m_s": float(np.quantile(speeds, .95)) if speeds.size else None,
        "interface_speed_max_m_s": float(speeds.max()) if speeds.size else None,
    }


def film_history(case):
    mesh = read_mesh(case)
    with h5py.File(paired(case), "r") as data:
        history = dense(data[FACE_UDM], len(mesh.c0))
    if history.ndim != 2 or history.shape[1] < FILM_HISTORY.stop:
        raise RuntimeError("Saved face UDM slots do not cover the film history")
    result = {}
    for zone in FILM_WALLS[:2]:
        faces = face_ids(mesh, zone)
        geometry = mesh.xy[mesh.edges[faces]]
        swap = ((geometry[:, 0, 0] > geometry[:, 1, 0])
                | ((geometry[:, 0, 0] == geometry[:, 1, 0])
                   & (geometry[:, 0, 1] > geometry[:, 1, 1])))
        geometry[swap] = geometry[swap, ::-1]
        keys = geometry.reshape(-1, 4)
        order = np.lexsort(keys[:, ::-1].T)
        values = history[faces[order], FILM_HISTORY]
        if not np.isfinite(values).all():
            raise RuntimeError(f"Invalid film history in accepted wall zone {zone}")
        result[zone] = keys[order], values
    return result


def verify_film_history(before, after):
    current = film_history(after)
    for zone, (expected_geometry, expected_values) in before.items():
        geometry, values = current[zone]
        if not (np.array_equal(expected_geometry, geometry) and np.array_equal(expected_values, values)):
            raise RuntimeError(f"Topology changed area or history on protected film wall {zone}")


def adapt_interface(solver, work_dir, *, levels=2, buffer_layers=2, coarsen=False,
                    enable_axis_cleanup=False, accepted_case=None, max_active_cells=200000):
    """Adapt from an accepted pair, verify film histories, and rebind the UDF."""
    if solver.settings.solution.run_calculation.iterating():
        raise RuntimeError("Pause at an accepted Fluent step before changing mesh topology")
    work = Path(work_dir).resolve()
    work.mkdir(parents=True, exist_ok=True)
    out = work / "moving_amr_receipt.json"
    if out.exists():
        raise FileExistsError(out)
    accepted_clock = native_clock(solver)
    if accepted_case is None:
        demand(solver, "axis_harness_sync")
        accepted_case = snapshot(solver, work / "accepted.cas.h5", accepted_clock)
    else:
        accepted_case = Path(accepted_case).resolve()
        if not accepted_case.is_file() or not same_clock(clock(paired(accepted_case)), accepted_clock):
            raise RuntimeError("Use the currently loaded accepted case/data pair for moving AMR")
    pre = measure_interface(accepted_case, levels=levels, buffer_layers=buffer_layers)
    receipt = {
        "before_case": str(accepted_case),
        "accepted_clock": accepted_clock,
        "coverage_before": pre,
        "topology_changed": False,
        "udf_resumed": False,
    }
    if not pre["has_interface"] or not (pre["candidate_cells"] or coarsen):
        receipt["status"] = "NO_ACTIVE_INTERFACE" if not pre["has_interface"] else "NO_ELIGIBLE_REFINEMENT"
        receipt["coverage_after"] = pre
        return report(out, receipt)
    history = film_history(accepted_case)
    native = refine_interface(
        solver, work / "native_refine", levels=levels, buffer_layers=buffer_layers,
        protect_walls=True, coarsen=coarsen, interface_selector=select_interface,
        accepted_case=accepted_case, max_active_cells=max_active_cells,
    )
    current = Path(native["case"])
    verify_film_history(history, current)
    if native["requires_resume"]:
        demand(solver, PREFIX + "_resume")
        if enable_axis_cleanup:
            demand(solver, "axis_drop_enable_auto")
        receipt["udf_resumed"] = True
    if not same_clock(native_clock(solver), accepted_clock):
        raise RuntimeError("Moving AMR or UDF resume altered the accepted step")
    receipt.update(
        status="READY_FOR_NEXT_SEGMENT",
        case=str(current),
        data=str(paired(current)),
        native=native,
        topology_changed=bool(native["passes"] or (native["coarsening"] or {}).get("removed_active_cells")),
        protected_film_history_exact=True,
        coverage_after=measure_interface(current, levels=levels, buffer_layers=buffer_layers),
    )
    return report(out, receipt)

