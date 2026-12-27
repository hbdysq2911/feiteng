"""Read accepted fields, physical clocks and diagnostics from native Fluent CFF."""

import math

import h5py
import numpy as np

from model_profiles import UDM_COUNT, history_signature
from portable_case import clock
from run_portable import demand
from seed_mesh import dense, face_ids, paired, read_alpha, read_mesh, revolved_volume, polygons

TICKS_PER_SECOND = 10**12


def to_ticks(physical_time):
    if not math.isfinite(physical_time):
        raise ValueError(f"Invalid time {physical_time!r}")
    return round(physical_time * TICKS_PER_SECOND)


def seconds(ticks):
    return ticks / TICKS_PER_SECOND


def sample(solver, path, expected_step, expected_ticks):
    demand(solver, "axis_harness_sync")
    solver.settings.file.write_case_data(file_name=path.as_posix())
    observed_time, observed_step = clock(paired(path))
    if observed_step != expected_step or abs(to_ticks(observed_time)-expected_ticks) > 1:
        raise RuntimeError(f"Expected step {expected_step} at {seconds(expected_ticks):.12g} s, "
                           f"found step {observed_step} at {observed_time:.12g} s")
    return path


def closure_readback(path, profile):
    mesh = read_mesh(path)
    alpha = read_alpha(path, mesh)
    step_time, step = clock(paired(path))
    fluid = mesh.fluid
    count = len(fluid)
    with h5py.File(paired(path), "r") as h:
        fields = h["results/1/phase-1/cells"]
        u, v, p = [dense(fields[k], count).ravel()[fluid] for k in ("SV_U","SV_V","SV_P")]
        udm = dense(fields["SV_UDM_I"], count)[fluid]
        history = dense(h["results/1/phase-1/faces/SV_UDM_I"],len(mesh.c0))
    walls = np.r_[face_ids(mesh, 37), face_ids(mesh, 40)]
    if not len(walls) or history.shape[1] != UDM_COUNT or udm.shape[1] != UDM_COUNT:
        raise RuntimeError("Saved case/data lack the interface-heat UDM layout")
    if not np.all(np.isfinite(udm)) or not np.isfinite(u+v+p).all():
        raise RuntimeError("Saved fluid fields contain nonfinite values")
    if (not np.allclose(history[walls,24], step_time, rtol=0.0, atol=2e-12)
            or not np.all(history[walls,31] == history_signature(profile))
            or not np.all(history[walls,48] == step)):
        raise RuntimeError("Saved step does not match accepted wall history and closure")
    volume = np.zeros(count)
    for i, shape in polygons(mesh, fluid):
        volume[i] = revolved_volume(shape)
    weight = volume[fluid]
    cur = udm[:,27]
    raw = udm[:,26]
    area = udm[:,64]
    used_area = udm[:,65]
    transported = np.hypot(u,v)
    film = udm[:,29]
    return {
        "flow_time_s": step_time, "time_step": step, "profile": profile,
        "seed_time_s": float(history[walls[0],47]),
        "local_peak_speed_m_s": float(np.max(transported)),
        "gauge_pressure_pa": [float(p.min()), float(p.max())],
        "vapor_volume_m3": float(np.dot(alpha[fluid], weight)),
        "gross_macro_evaporation_kg_s": float(np.dot(np.maximum(cur, 0), weight)),
        "gross_macro_condensation_kg_s": float(np.dot(np.maximum(-cur, 0), weight)),
        "absolute_raw_to_applied_macro_difference_kg_s": float(np.dot(np.abs(raw-cur), weight)),
        "film_evaporation_kg_s": float(np.dot(film, weight)),
        "active_film_faces": int(np.count_nonzero(history[walls,20] > 1.0e-9)),
        "evaporating_faces_last_step": int(np.count_nonzero(history[walls,35] > 0.0)),
        "absolute_raw_to_applied_film_difference_kg_s": float(np.dot(np.abs(udm[:,28]-film),weight)),
        "geometrically_reconstructed_m2": float(np.dot(area, weight)),
        "thermally_usable_m2": float(np.dot(used_area, weight)),
        "thermal_balance_residual_max_w_m2": None,  # obsolete fitted interface-temperature residual
        "source_courant_max": float(np.max(udm[:,32])),
    }
