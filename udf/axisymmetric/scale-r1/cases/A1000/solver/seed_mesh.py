"""Prepare the axisymmetric pit nucleus and refine its active interface in Fluent 25.1."""
from dataclasses import dataclass
import json
import math
from pathlib import Path
import shutil

import h5py
from model_profiles import UDM_COUNT
import numpy as np

from portable_case import clock

PIT = 84
POOL = 138
COPPER = 111
PIT_WALL = 37
PIT_WALL_AXIAL_START = 0.010 - 0.00020*1.0
PLATFORM = 40
PLATFORM_RADIUS = 0.0015
WALL_STRIP_NEIGHBOR_RINGS = 2
FILM_WALLS = (37, 40, 5, 4)
FLUIDS = (PIT, POOL)
UDM_SLOT = 63
UDM = "results/1/phase-1/cells/SV_UDM_I"
VOF = "results/1/phase-3/cells/SV_VOF"
FIELD = "udm-63"
SEED_CFF = "pmf_seed_target"
PRESSURE_CFF = "pmf_seed_gauge_pressure"
PRESSURE_UDM_SLOT = 62
TEMPERATURE_CFF = "pmf_seed_temperature"
TEMPERATURE_UDM_SLOT = 60
PRESSURE = "results/1/phase-1/cells/SV_P"
SEED_SIGMA_N_M = 0.059
SEED_GAS_ANGLE_DEG = 125.0
SCALE_R1 = 1.0
SEED_APEX_BELOW_LIP_M = SCALE_R1 * 50.0e-6
_SEED_QUADRATURE = np.polynomial.legendre.leggauss(12)
REGISTER = "pmf_interface_band"


@dataclass
class Mesh:
    zones: np.ndarray
    faces: dict
    xy: np.ndarray
    edges: np.ndarray
    c0: np.ndarray
    c1: np.ndarray
    live: np.ndarray
    live_faces: np.ndarray
    levels: np.ndarray
    parent: np.ndarray

    @property
    def fluid(self):
        return self.live & np.isin(self.zones, FLUIDS)

    @property
    def fluid_edges(self):
        fluid = self.fluid
        mask = self.live_faces & (self.c1 >= 0) & fluid[self.c0] & fluid[self.c1]
        return self.c0[mask], self.c1[mask]


def paired(case):
    case = Path(case).resolve()
    if not case.name.endswith(".cas.h5"):
        raise ValueError(f"Expected .cas.h5: {case}")
    return case.with_name(case.name.removesuffix(".cas.h5") + ".dat.h5")


def section(block):
    return int(np.asarray(block.attrs["minId"]).item()) - 1, int(np.asarray(block.attrs["maxId"]).item())


def dense(group, count, default=np.nan):
    blocks = list(group.values())
    if not blocks:
        raise ValueError(f"No CFF storage blocks in {group.name}")
    answer = np.full((count,) + blocks[0].shape[1:], default)
    assigned = np.zeros(count, dtype=bool)
    for block in blocks:
        lo, hi = section(block)
        if not 0 <= lo < hi <= count or hi - lo != len(block) or assigned[lo:hi].any():
            raise ValueError(f"Invalid CFF storage span {block.name}")
        answer[lo:hi] = block[()]
        assigned[lo:hi] = True
    return answer


def topology(group):
    return {
        int(z): (int(lo) - 1, int(hi), int(kind))
        for z, lo, hi, kind in zip(
            group["id"][()], group["minId"][()], group["maxId"][()],
            group["zoneType"][()], strict=True
        )
    }


def refinement_tree(cells, count):
    parent = np.full(count, -1, dtype=int)
    inactive = np.zeros(count, dtype=bool)
    if "tree" in cells:
        for block in cells["tree"].values():
            lo, hi = section(block)
            children = block["kids"][()].astype(int) - 1
            family_sizes = block["nkids"][()]
            if len(family_sizes) != hi - lo or int(np.sum(family_sizes, dtype=np.int64)) != len(children):
                raise ValueError("Invalid CFF refinement tree")
            if np.any(children < 0) or np.any(children >= count) or len(np.unique(children)) != len(children):
                raise ValueError("Invalid CFF child IDs")
            if np.any(parent[children] != -1):
                raise ValueError("CFF cell has more than one parent")
            parent[children] = np.repeat(np.arange(lo, hi), family_sizes)
            inactive[lo:hi] = family_sizes > 0
    depth = np.zeros(count, dtype=int)
    ancestors = parent.copy()
    for _ in range(32):
        child = ancestors >= 0
        if not child.any():
            return depth, inactive, parent
        depth[child] += 1
        ancestors[child] = parent[ancestors[child]]
    raise ValueError("CFF refinement tree is cyclic or deeper than 32 levels")


def read_mesh(case):
    with h5py.File(case, "r") as h5:
        root = h5["meshes/1"]
        cells = topology(root["cells/zoneTopology"])
        faces = topology(root["faces/zoneTopology"])
        if not all(zone in cells for zone in (*FLUIDS, COPPER)):
            raise ValueError("Unexpected pit, pool, or copper region ID")
        nc = max(hi for _, hi, _ in cells.values())
        nf = max(hi for _, hi, _ in faces.values())
        nn = int(max(root["nodes/zoneTopology/maxId"][()]))
        xy = dense(root["nodes/coords"], nn)
        if xy.shape != (nn, 2):
            raise ValueError("Expected two-dimensional coordinates")
        edges = np.full((nf, 2), -1, dtype=int)
        for block in root["faces/nodes"].values():
            lo, hi = section(block)
            if not np.all(block["nnodes"][()] == 2):
                raise ValueError("Non-line face in a two-dimensional mesh")
            edges[lo:hi] = block["nodes"][()].reshape(-1, 2) - 1
        zones = np.full(nc, -1, dtype=int)
        for zone, (lo, hi, _) in cells.items():
            zones[lo:hi] = zone
        c0 = dense(root["faces/c0"], nf, 0).ravel().astype(int) - 1
        c1 = dense(root["faces/c1"], nf, 0).ravel().astype(int) - 1
        levels, inactive, parent = refinement_tree(root["cells"], nc)
    live = np.isin(zones, (*FLUIDS, COPPER)) & ~inactive
    live_faces = (c0 >= 0) & live[c0] & ((c1 < 0) | live[c1]) & np.all(edges >= 0, axis=1)
    for lo, hi, kind in faces.values():
        if kind == 31:
            live_faces[lo:hi] = False
    return Mesh(zones, faces, xy, edges, c0, c1, live, live_faces, levels, parent)


def read_alpha(case, mesh):
    with h5py.File(paired(case), "r") as h5:
        alpha = dense(h5[VOF], len(mesh.zones)).ravel()
    if not np.isfinite(alpha[mesh.fluid]).all() or np.any((alpha[mesh.fluid] < -1e-10) | (alpha[mesh.fluid] > 1 + 1e-10)):
        raise ValueError("Invalid active VOF field")
    return alpha


def polygons(mesh, select):
    vertices = {int(cell): set() for cell in np.flatnonzero(select)}
    for face in np.flatnonzero(mesh.live_faces & (select[mesh.c0] | ((mesh.c1 >= 0) & select[mesh.c1]))):
        for cell in (mesh.c0[face], mesh.c1[face]):
            if cell in vertices:
                vertices[cell].update(mesh.edges[face])
    for cell, ids in vertices.items():
        if len(ids) < 3:
            raise ValueError(f"Active CFF cell {cell + 1} has fewer than three vertices")
        points = mesh.xy[sorted(ids)]
        offset = points - points.mean(axis=0)
        order = np.argsort(np.arctan2(offset[:, 1], offset[:, 0]))
        yield cell, points[order]


def revolved_volume(points):
    if len(points) < 3:
        return 0.0
    origin = points.mean(axis=0)
    local = points - origin
    following = np.roll(local, -1, axis=0)
    cross = local[:, 0] * following[:, 1] - local[:, 1] * following[:, 0]
    moment = np.dot(local[:, 1] + following[:, 1], cross) / 6
    return float(2 * np.pi * abs(0.5 * origin[1] * cross.sum() + moment))


@dataclass(frozen=True)
class SeedCap:
    lip_x_m: float
    apex_x_m: float
    contact_x_m: float
    contact_r_m: float
    center_x_m: float
    radius_m: float
    contact_angle_gas_deg: float
    geometric_contact_angle_gas_deg: float
    surface_tension_n_m: float

    @property
    def laplace_jump_pa(self):
        return 2.0 * self.surface_tension_n_m / self.radius_m


def seed_geometry(mesh, angle_deg=SEED_GAS_ANGLE_DEG, sigma=SEED_SIGMA_N_M,
                  apex_below_lip_m=SEED_APEX_BELOW_LIP_M):
    """Construct the spherical meniscus from the local pit-wall taper."""
    platform_nodes = mesh.xy[mesh.edges[face_ids(mesh, PLATFORM)]].reshape(-1, 2)
    lip_x = float(platform_nodes[:, 0].mean())
    if np.max(np.abs(platform_nodes[:, 0] - lip_x)) > 2e-9:
        raise ValueError("Balanced seed requires a flat platform normal to the axial direction")
    wall_nodes = mesh.xy[mesh.edges[face_ids(mesh, PIT_WALL)]].reshape(-1, 2)
    wall_nodes = np.unique(wall_nodes, axis=0)
    strip = wall_nodes[wall_nodes[:, 0] >= lip_x - SCALE_R1 * 0.45e-3]
    if len(strip) < 3:
        raise ValueError("Too few pit-wall points to fit the contact-line taper")
    x, r = strip.T
    wall_slope, lip_r = np.polyfit(x - lip_x, r, 1)
    if max(np.abs(r - (wall_slope * (x - lip_x) + lip_r))) > 2e-9 or wall_slope <= 0:
        raise ValueError("Balanced seed requires a straight outward taper at the contact line")
    if not np.isfinite(sigma) or sigma <= 0 or apex_below_lip_m <= 0:
        raise ValueError("Balanced seed requires positive surface tension and an apex below the lip")
    flat_gas_angle = np.arctan2(1., wall_slope)
    interface_tilt = np.deg2rad(angle_deg) - flat_gas_angle
    if not 0.0 < interface_tilt < np.pi / 2:
        raise ValueError("Selected gas-side angle does not admit this convex spherical-cap branch")
    half_tilt = np.tan(interface_tilt / 2.0)
    contact_x = lip_x - (apex_below_lip_m + lip_r * half_tilt) / (1. + wall_slope * half_tilt)
    contact_r = lip_r + wall_slope * (contact_x - lip_x)
    if contact_x <= x.min() or contact_x >= x.max() or contact_r <= 0:
        raise ValueError("Spherical seed contact point is outside the fitted pit-wall taper")
    radius = contact_r / np.sin(interface_tilt)
    center_x = contact_x - radius * np.cos(interface_tilt)
    apex_x = center_x + radius
    if abs(apex_x - (lip_x - apex_below_lip_m)) > 1e-12:
        raise RuntimeError("Spherical seed did not place its apex at the requested depth")
    # A direction into the curved surface and one into the gas-wetted wall.
    interface_tangent = np.array([np.tan(interface_tilt), -1.0])
    gas_wall_tangent = np.array([-1.0, -wall_slope])
    cosine = np.dot(interface_tangent, gas_wall_tangent) / (
        np.linalg.norm(interface_tangent) * np.linalg.norm(gas_wall_tangent))
    actual_angle = np.rad2deg(np.arccos(np.clip(cosine, -1., 1.)))
    return SeedCap(lip_x, float(apex_x), float(contact_x), float(contact_r),
                   float(center_x), float(radius), float(angle_deg), float(actual_angle), float(sigma))


def clipped_cap_volume(points, cap):
    """Integrate radial slices of a convex polygon below the upper sphere branch."""
    shifted = points - [cap.center_x_m, 0.]
    low_r, high_r = shifted[:, 1].min(), shifted[:, 1].max()
    radius = cap.radius_m
    if low_r >= radius:
        return 0.0
    high_r = min(high_r, radius)
    edge_end = np.roll(shifted, -1, axis=0)
    edge_delta = edge_end - shifted
    breakpoints = [low_r, high_r, *shifted[(shifted[:, 1] > low_r) & (shifted[:, 1] < high_r), 1]]
    for origin, delta in zip(shifted, edge_delta, strict=True):
        a = np.dot(delta, delta)
        if a <= 0:
            continue
        b = np.dot(origin, delta)
        discriminant = b * b - a * (np.dot(origin, origin) - radius * radius)
        if discriminant < 0:
            continue
        root = np.sqrt(discriminant)
        for t in ((-b - root) / a, (-b + root) / a):
            if 0.0 < t < 1.0:
                axial, radial = origin + t * delta
                if axial >= 0.0 and low_r < radial < high_r:
                    breakpoints.append(radial)
    breaks = np.unique(breakpoints)
    abscissas, weights = _SEED_QUADRATURE
    volume_by_radians = 0.0
    for lower, upper in zip(breaks[:-1], breaks[1:], strict=True):
        half = 0.5 * (upper - lower)
        if half < 1e-15:
            continue
        midpoint = 0.5 * (lower + upper)
        sliced = (midpoint > np.minimum(shifted[:, 1], edge_end[:, 1])) & (
            midpoint < np.maximum(shifted[:, 1], edge_end[:, 1]))
        if np.count_nonzero(sliced) != 2:
            raise ValueError("Spherical seed integration requires convex active cell polygons")
        r_grid = midpoint + half * abscissas
        line = shifted[sliced, 0, None] + edge_delta[sliced, 0, None] * (
            r_grid - shifted[sliced, 1, None]) / edge_delta[sliced, 1, None]
        first_x = line.min(axis=0)
        last_x = line.max(axis=0)
        sphere_x = np.sqrt(np.maximum(0., radius * radius - r_grid * r_grid))
        gas_width = np.maximum(0., np.minimum(last_x, sphere_x) - first_x)
        volume_by_radians += half * np.dot(weights, r_grid * gas_width)
    return float(2 * np.pi * volume_by_radians)


def seed_target(mesh, cap):
    alpha = np.zeros(len(mesh.zones), dtype=float)
    gas_volume = 0.0
    for cell, points in polygons(mesh, mesh.live & (mesh.zones == PIT)):
        volume = revolved_volume(points)
        if volume <= 0:
            raise ValueError(f"Nonpositive axisymmetric volume in pit cell {cell + 1}")
        x, r = points.T
        if x.max() <= cap.contact_x_m:
            alpha[cell] = 1.0
        elif x.min() < cap.apex_x_m and r.min() < cap.contact_r_m:
            clipped = clipped_cap_volume(points, cap)
            if clipped > volume * (1. + 1e-7):
                raise RuntimeError(f"Seed integration exceeded full volume of cell {cell + 1}")
            alpha[cell] = np.clip(clipped / volume, 0., 1.)
        gas_volume += volume * alpha[cell]
    pit = mesh.live & (mesh.zones == PIT)
    if gas_volume <= 0 or np.all(alpha[pit] == 1.0):
        raise ValueError("Spherical seed failed to leave both vapour and liquid in the pit")
    return alpha, gas_volume


def native_clock(solver):
    evaluate = solver.scheme_eval.scheme_eval
    return float(evaluate("(rpgetvar 'flow-time)")), int(evaluate("(rpgetvar 'time-step)"))


def same_clock(observed, expected):
    """Compare the exact step and absolute physical time within one controller tick."""
    return observed[1] == expected[1] and math.isclose(observed[0], expected[0], rel_tol=0.0, abs_tol=1e-12)


def snapshot(solver, case, expected_clock):
    case = Path(case).resolve()
    if case.exists() or paired(case).exists():
        raise FileExistsError(case)
    solver.settings.file.write_case_data(file_name=case.as_posix())
    if not case.is_file() or not paired(case).is_file():
        raise RuntimeError(f"Incomplete Fluent output pair: {case}")
    if not (same_clock(clock(paired(case)), expected_clock) and same_clock(native_clock(solver), expected_clock)):
        raise RuntimeError("Fluent changed the physical time or step while preparing the case")
    return case


def stage_udm(source, target, mesh, values, *, pressure=None, temperature=None):
    source = Path(source)
    target = Path(target)
    if target.exists():
        raise FileExistsError(target)
    with source.open("rb") as src, target.open("xb") as dst:
        shutil.copyfileobj(src, dst)
    checked = np.zeros(len(mesh.zones), dtype=bool)
    with h5py.File(target, "r+") as h5:
        for block in h5[UDM].values():
            lo, hi = section(block)
            if block.shape != (hi - lo, UDM_COUNT):
                raise ValueError(f"Expected native {UDM_COUNT}-slot global cell UDM")
            block[:, UDM_SLOT] = values[lo:hi]
            if pressure is not None:
                block[:, PRESSURE_UDM_SLOT] = pressure[lo:hi]
            if temperature is not None:
                block[:, TEMPERATURE_UDM_SLOT] = temperature[lo:hi]
            checked[lo:hi] = True
        if not np.all(checked[mesh.fluid]):
            raise ValueError("Missing staged UDM storage on active fluid cells")
    return target


def report(path, receipt):
    with Path(path).open("x", encoding="utf-8") as file:
        json.dump(receipt, file, indent=2, ensure_ascii=False, allow_nan=False)
        file.write("\n")
    return receipt


def ensure_staged_cff(functions, name, slot):
    token = f"udm_{slot}"
    if name not in functions.get_object_names():
        functions.create(name=name, custom_field_function=token)
    expression = functions[name].custom_field_function.get_state()
    if not isinstance(expression, str) or expression.strip() not in {token, f"udm-{slot}"}:
        raise RuntimeError(f"Unexpected Fluent field function {name}={expression!r}")


def read_pressure(data, mesh):
    with h5py.File(data, "r") as result:
        gauge_pressure = dense(result[PRESSURE], len(mesh.zones)).ravel()
    if not np.all(np.isfinite(gauge_pressure[mesh.fluid])):
        raise RuntimeError("The initialized fluid gauge-pressure field contains nonfinite values")
    return gauge_pressure


def axial_centroid(points):
    origin = points.mean(axis=0)
    local = points - origin
    following = np.roll(local, -1, axis=0)
    cross = local[:, 0] * following[:, 1] - local[:, 1] * following[:, 0]
    return float(origin[0] + np.dot(local[:, 0] + following[:, 0], cross) / (3.0 * cross.sum()))


def balanced_seed_pressure(solver, data, mesh, cap, alpha, liquid_pressure):
    """Integrate the vapor/liquid hydrostatic difference from the cap apex."""
    gauge = np.where(mesh.fluid, liquid_pressure, 0.0)
    seed_cells = mesh.fluid & (alpha > 0.0)
    x = np.full(len(alpha), np.nan)
    for cell, points in polygons(mesh, seed_cells):
        x[cell] = axial_centroid(points)

    eval_scheme = solver.scheme_eval.scheme_eval
    gravity = tuple(float(eval_scheme(f"(rpgetvar 'gravity/{component})"))
                    for component in ("x", "y", "z")) if eval_scheme("(rpgetvar 'gravity?)") else (0., 0., 0.)
    if not np.isfinite(gravity).all() or any(abs(value) > 1e-12 for value in gravity[1:]):
        raise RuntimeError("The axisymmetric seed requires finite axial gravity")
    with h5py.File(data, "r") as result:
        densities = []
        for phase in ("phase-2", "phase-3"):
            key = f"results/1/{phase}/cells/SV_DENSITY"
            values = dense(result[key], len(mesh.zones)).ravel()[mesh.fluid]
            density = float(values[0])
            if not np.isfinite(density) or density <= 0 or not np.allclose(values, density, rtol=1e-10, atol=0.):
                raise RuntimeError("Balanced axisymmetric seeding requires positive constant phase densities")
            densities.append(density)
    density_liquid, density_vapor = densities
    slope_correction = (density_vapor - density_liquid) * gravity[0]
    jump = cap.laplace_jump_pa + slope_correction * (x[seed_cells] - cap.apex_x_m)
    gauge[seed_cells] += alpha[seed_cells] * jump
    return gauge, x, {
        "gravity_x_m_s2": gravity[0],
        "liquid_density_kg_m3": density_liquid,
        "vapor_density_kg_m3": density_vapor,
        "vapor_slope_correction_pa_m": slope_correction,
        "axial_pressure_anchor_m": cap.apex_x_m,
        "laplace_jump_at_anchor_pa": cap.laplace_jump_pa,
    }


def seed_density_history(data_path, mesh):
    """Read the temporal mixture density layers for active fluid cells."""
    with h5py.File(data_path, "r") as data:
        mix = data["results/1/phase-1/cells"]
        previous_fields = ["SV_DENSITY_M1"]
        if "SV_DENSITY_M2" in mix:
            previous_fields.append("SV_DENSITY_M2")
        return {name: dense(mix[name], len(mesh.zones)).ravel()[mesh.fluid]
                for name in ("SV_DENSITY", *previous_fields)}


def synchronize_seed_density(solver, work, case, mesh, initial_clock):
    """The phase patch already initializes VOF history. Match mixture rho to it."""
    original = paired(case)
    density = seed_density_history(original, mesh)
    current = density.pop("SV_DENSITY")
    staged = work / "seed_density_history_staged.dat.h5"
    shutil.copyfile(original, staged)
    with h5py.File(staged, "r+") as data:
        mix = data["results/1/phase-1/cells"]
        full_current = dense(mix["SV_DENSITY"], len(mesh.zones)).ravel()
        for field in density:
            for block in mix[field].values():
                start, stop = section(block)
                active = mesh.fluid[start:stop]
                if active.any():
                    saved = block[()]
                    saved.ravel()[active] = full_current[start:stop][active]
                    block[...] = saved
    solver.settings.file.read_data(file_name=staged.as_posix())
    balanced = snapshot(solver, work / "seeded_balanced.cas.h5", initial_clock)
    observed = seed_density_history(paired(balanced), mesh)
    if any(not np.array_equal(layer, current) for layer in observed.values()):
        raise RuntimeError("Fluent did not retain the seeded mixture density histories")
    return balanced, {
        "history_fields": list(density),
        "fluid_cells_adjusted": int(np.count_nonzero(
            np.logical_or.reduce([np.abs(layer - current) > 1e-8 for layer in density.values()]))),
        "maximum_density_difference_before_kg_m3": float(max(
            np.max(np.abs(layer - current)) for layer in density.values())),
        "maximum_density_difference_after_kg_m3": 0.0,
    }


def apply_seed(solver, work_dir, *, patch_pressure=True, seed_vapor_temperature=None):
    """Patch the pit nucleus, its hydrostatic pressure and capillary jump."""
    work = Path(work_dir).resolve()
    work.mkdir(parents=True)
    initial_clock = native_clock(solver)
    before = snapshot(solver, work / "before_seed.cas.h5", initial_clock)
    mesh = read_mesh(before)
    cap = seed_geometry(mesh)
    alpha, gas_volume = seed_target(mesh, cap)
    initial_pressure = read_pressure(paired(before), mesh)
    pressure_target = None
    pressure_balance = None
    if patch_pressure:
        pressure_target, seed_x, pressure_balance = balanced_seed_pressure(
            solver, paired(before), mesh, cap, alpha, initial_pressure)
    temperature_target = None
    if seed_vapor_temperature is not None:
        with h5py.File(paired(before), "r") as data:
            initial = dense(data["results/1/phase-1/cells/SV_T"],len(mesh.zones)).ravel()
        temperature_target = np.where(mesh.fluid,initial,0.0)
        # Conserve the phase-volume-weighted sensible heat of the prescribed
        # liquid and vapor temperatures within one-temperature VOF cut cells.
        cp_rho_l, cp_rho_v = 998.2 * 4182.0, 0.5542 * 2014.0
        ml = (1.0-alpha[mesh.fluid]) * cp_rho_l
        mv = alpha[mesh.fluid] * cp_rho_v
        temperature_target[mesh.fluid] = (
            ml*initial[mesh.fluid]+mv*seed_vapor_temperature
        )/(ml+mv)
    target = stage_udm(paired(before), work / "seed_staged.dat.h5", mesh, alpha,
                       pressure=pressure_target, temperature=temperature_target)
    settings = solver.settings
    settings.file.read_data(file_name=target.as_posix())
    functions = settings.results.custom_field_functions
    ensure_staged_cff(functions, SEED_CFF, UDM_SLOT)
    domains = solver.fields.solution_variable_info.get_zones_info().domains
    fluid_zones = settings.setup.cell_zone_conditions.fluid.get_object_names()
    if "phase-2" not in domains or not {"aokeng", "liuti"} <= set(fluid_zones):
        raise RuntimeError("Missing phase-2 or expected pit/pool cell zones")
    patch = settings.solution.initialization.patch.calculate_patch
    patch(
        domain="phase-2", cell_zones=["aokeng", "liuti"], registers=[], variable="mp",
        reference_frame="Relative to Cell Zone", use_custom_field_function=True,
        custom_field_function_name=SEED_CFF, value=0.0,
    )
    if patch_pressure:
        ensure_staged_cff(functions, PRESSURE_CFF, PRESSURE_UDM_SLOT)
        patch(
            domain="mixture", cell_zones=["aokeng", "liuti"], registers=[], variable="pressure",
            reference_frame="Relative to Cell Zone", use_custom_field_function=True,
            custom_field_function_name=PRESSURE_CFF, value=0.0,
        )
    if temperature_target is not None:
        ensure_staged_cff(functions, TEMPERATURE_CFF, TEMPERATURE_UDM_SLOT)
        patch(
            domain="mixture", cell_zones=["aokeng", "liuti"], registers=[], variable="temperature",
            reference_frame="Relative to Cell Zone", use_custom_field_function=True,
            custom_field_function_name=TEMPERATURE_CFF, value=0.0,
        )
    after = snapshot(solver, work / "seeded.cas.h5", initial_clock)
    density_history = None
    if patch_pressure:
        after, density_history = synchronize_seed_density(solver, work, after, mesh, initial_clock)
    saved = read_alpha(after, mesh)
    max_error = float(np.max(np.abs(saved[mesh.fluid] - alpha[mesh.fluid])))
    pool = mesh.live & (mesh.zones == POOL)
    if max_error > 1e-7 or np.any(saved[pool] > 1e-12):
        raise RuntimeError(f"Fluent seed readback did not match the pit-only target: {max_error:g}")
    gauge_saved = read_pressure(paired(after), mesh)
    expected = pressure_target if patch_pressure else initial_pressure
    p_error = float(np.max(np.abs(gauge_saved[mesh.fluid] - expected[mesh.fluid])))
    # Fluent evaluates the custom field function at single-precision resolution.
    if p_error > 5e-5:
        raise RuntimeError(f"Fluent seed pressure readback differs from the target by {p_error:g} Pa")
    pure_vapor = mesh.fluid & (saved >= 1.0 - 1e-10)
    thermal_receipt = None
    if temperature_target is not None:
        with h5py.File(paired(after),"r") as data:
            actual = dense(data["results/1/phase-1/cells/SV_T"],len(mesh.zones)).ravel()
        error = float(np.max(np.abs(actual[mesh.fluid]-temperature_target[mesh.fluid])))
        if error>5e-5:
            raise RuntimeError(f"Seed temperature differs from the target by {error:g} K")
        thermal_receipt = {"equilibrium_vapor_temperature_k": seed_vapor_temperature,
                           "max_temperature_readback_error_k":error,
                           "max_liquid_outside_seed_patch_error_k":
                              float(np.max(np.abs(actual[mesh.fluid&(alpha==0)]-initial[mesh.fluid&(alpha==0)]))),
                           "old_pure_vapor_temperature_k":[float(initial[pure_vapor].min()),float(initial[pure_vapor].max())],
                           "new_pure_vapor_temperature_k":[float(actual[pure_vapor].min()),float(actual[pure_vapor].max())]}
    applied = gauge_saved[pure_vapor] - initial_pressure[pure_vapor]
    if pressure_balance is not None:
        axial = seed_x[pure_vapor]
        if axial.size >= 2 and np.ptp(axial) > 0:
            pressure_balance.update(
                pure_vapor_axial_slope_before_pa_m=float(np.polyfit(axial, initial_pressure[pure_vapor], 1)[0]),
                pure_vapor_axial_slope_after_pa_m=float(np.polyfit(axial, gauge_saved[pure_vapor], 1)[0]),
                applied_axial_slope_correction_pa_m=float(np.polyfit(axial, applied, 1)[0]),
            )
        pressure_balance["max_unseeded_fluid_pressure_change_pa"] = float(
            np.max(np.abs(gauge_saved[mesh.fluid & (alpha == 0.)] - initial_pressure[mesh.fluid & (alpha == 0.)])))
    return report(work / "seed_receipt.json", {
        "case": str(after), "data": str(paired(after)), "clock": initial_clock,
        "cap": {**vars(cap), "laplace_jump_pa": cap.laplace_jump_pa},
        "target_seed_vapor_mm3": gas_volume * 1e9,
        "pit_mixed_cells": int(np.count_nonzero((saved > 1e-7) & (saved < 1 - 1e-7) & (mesh.zones == PIT))),
        "pool_max_alpha": float(saved[pool].max()), "max_alpha_error": max_error,
        "pressure_patch_applied": patch_pressure, "max_gauge_pressure_error_pa": p_error,
        "hydrostatic_pressure_balance": pressure_balance,
        "mixture_density_history": density_history, "thermal_initialization": thermal_receipt,
        "pure_vapor_pressure_increment_pa": [float(applied.min()), float(applied.max())],
    })


def expand(mark, edges, iterations):
    left, right = edges
    mark = mark.copy()
    for _ in range(iterations):
        touch = mark[left] | mark[right]
        mark[left[touch]] = True
        mark[right[touch]] = True
    return mark


def primary_interface(mesh, alpha):
    """Active fluid crossing faces and mixed cells connected to the pit bubble."""
    left, right = mesh.fluid_edges
    reachable = mesh.fluid & (alpha > 0.01)
    links = reachable[left] & reachable[right]
    connected_left, connected_right = left[links], right[links]
    bubble = reachable & (mesh.zones == PIT)
    while True:
        updated = expand(bubble, (connected_left, connected_right), 1)
        if np.array_equal(updated, bubble):
            break
        bubble = updated
    crossing = ((alpha[left] >= 0.5) != (alpha[right] >= 0.5)) & (bubble[left] | bubble[right])
    crossing_left, crossing_right = left[crossing], right[crossing]
    interface = bubble & (alpha < 0.99)
    interface[crossing_left] = True
    interface[crossing_right] = True
    return interface, crossing_left, crossing_right


def face_ids(mesh, zone):
    lo, hi, _ = mesh.faces[zone]
    ids = np.arange(lo, hi)
    return ids[mesh.live_faces[ids]]


def wall_endpoints(mesh):
    result = {}
    for zone in FILM_WALLS:
        endpoints = mesh.xy[mesh.edges[face_ids(mesh, zone)]]
        swap = (endpoints[:, 0, 0] > endpoints[:, 1, 0]) | (
            (endpoints[:, 0, 0] == endpoints[:, 1, 0]) & (endpoints[:, 0, 1] > endpoints[:, 1, 1])
        )
        endpoints[swap] = endpoints[swap, ::-1]
        endpoints = endpoints.reshape(-1, 4)
        result[zone] = endpoints[np.lexsort(endpoints[:, ::-1].T)]
    return result


def wall_protection(mesh):
    mark = np.zeros(len(mesh.zones), dtype=bool)
    for zone in FILM_WALLS[:2]:
        mark[mesh.c0[face_ids(mesh, zone)]] = True
    return expand(mark, mesh.fluid_edges, 2)


def wall_strip(mesh, zone, platform_radius=PLATFORM_RADIUS):
    """Local owners and two active-fluid neighbor rings at a selected film wall."""
    faces = face_ids(mesh, zone)
    endpoints = mesh.xy[mesh.edges[faces]]
    if zone == PIT_WALL:
        reaches = endpoints[:, :, 0].max(axis=1) >= PIT_WALL_AXIAL_START
    elif zone == PLATFORM:
        reaches = endpoints[:, :, 1].min(axis=1) <= platform_radius
    else:
        raise ValueError(f"Unexpected near-wall strip zone {zone}")
    owners = np.zeros(len(mesh.zones), dtype=bool)
    owners[mesh.c0[faces[reaches]]] = True
    if not np.any(owners) or not np.all(mesh.fluid[owners]):
        raise RuntimeError(f"Missing fluid wall owners in expected strip on zone {zone}")
    return owners, expand(owners, mesh.fluid_edges, WALL_STRIP_NEIGHBOR_RINGS)


def level_counts(mesh, mask):
    x, n = np.unique(mesh.levels[mask], return_counts=True)
    return {str(int(level)): int(count) for level, count in zip(x, n, strict=True)}


def audit_mesh(case, *, interface_selector=primary_interface, platform_radius=PLATFORM_RADIUS):
    mesh = read_mesh(case)
    alpha = read_alpha(case, mesh)
    interface, left, right = interface_selector(mesh, alpha)
    crossing_cells = np.zeros(len(mesh.zones), dtype=bool)
    crossing_cells[left] = True
    crossing_cells[right] = True
    marks = wall_protection(mesh)
    wall_strips = {}
    for zone in (PIT_WALL, PLATFORM):
        owners, strip = wall_strip(mesh, zone, platform_radius)
        wall_strips[str(zone)] = {
            "owners": level_counts(mesh, owners),
            "owners_plus_two_fluid_rings": level_counts(mesh, strip),
        }
    return {
        "active_cells": int(np.count_nonzero(mesh.live)),
        "active_levels": level_counts(mesh, mesh.live),
        "primary_interface_levels": level_counts(mesh, interface),
        "alpha_half_crossing_faces": len(left),
        "alpha_half_crossing_levels": level_counts(mesh, crossing_cells),
        "protected_near_wall_interface_levels": level_counts(mesh, interface & marks),
        "pre_refined_wall_strips": wall_strips,
        "walls": {str(zone): len(face_ids(mesh, zone)) for zone in FILM_WALLS},
    }


def set_choice(setting, requested):
    choices = setting.allowed_values()
    normalized = lambda text: text.strip().lower().replace(" ", "-").replace("_", "-")
    matching = [item for item in choices if normalized(item) == normalized(requested)]
    if len(matching) != 1:
        raise RuntimeError(f"Expected native option {requested!r}, available {choices!r}")
    setting.set_state(matching[0])


def mark_register(settings, name=REGISTER, bounds=(0.5, 1.5)):
    registers = settings.solution.cell_registers
    if name not in registers.get_object_names():
        registers.create(name=name)
    register = registers[name]
    set_choice(register.type.option, "field-value")
    field = register.type.field_value
    set_choice(field.field, FIELD)
    set_choice(field.derivative.option, "none")
    set_choice(field.scaling.option, "none")
    set_choice(field.option.option, "in-range")
    field.option.in_range.value1.set_state(bounds[0])
    field.option.in_range.value2.set_state(bounds[1])
    return register.get_state()


def coarsening_mark(mesh, interface, buffer_layers):
    """Select entire active fluid sibling families away from film and interface."""
    candidates = np.flatnonzero(mesh.parent >= 0)
    family_of = mesh.parent[candidates]
    avoid = expand(interface, mesh.fluid_edges, max(4, buffer_layers + 2)) | wall_protection(mesh)
    eligible = mesh.fluid[candidates] & ~avoid[candidates]
    members = np.bincount(family_of, minlength=len(mesh.zones))
    available = np.bincount(family_of[eligible], minlength=len(mesh.zones))
    mark = np.zeros(len(mesh.zones), dtype=bool)
    mark[candidates] = eligible & (members[family_of] == available[family_of])
    return mark


def check_film_walls(mesh, expected):
    found = wall_endpoints(mesh)
    for zone, old in expected.items():
        if not np.array_equal(old, found[zone]):
            raise RuntimeError(f"Grid adaptation changed protected film wall or shadow zone {zone}")


def try_coarsening(solver, work, case, initial_clock, buffer_layers, expected_walls, interface_selector):
    mesh = read_mesh(case)
    alpha = read_alpha(case, mesh)
    interface, _, _ = interface_selector(mesh, alpha)
    if not np.any(interface):
        raise RuntimeError("No primary VOF interface belongs to the pit")
    mark = coarsening_mark(mesh, interface, buffer_layers)
    marked = int(np.count_nonzero(mark))
    row = {"marked_active_children": marked, "protected_interface_rings": max(4, buffer_layers + 2)}
    if not marked:
        row["status"] = "NO_ELIGIBLE_FAMILIES"
        return case, row

    settings = solver.settings
    adapt = settings.mesh.adapt
    stage = stage_udm(paired(case), work / "coarsen_mark.dat.h5", mesh, mark)
    settings.file.read_data(file_name=stage.as_posix())
    row["mark_register"] = mark_register(settings)
    adapt.manual_coarsening_criteria.set_state(REGISTER)
    adapt.list_adaption_cells()
    adapt.adapt_mesh()
    adapt.manual_coarsening_criteria.set_state("none")
    after = snapshot(solver, work / "after_coarsening.cas.h5", initial_clock)
    observed = read_mesh(after)
    check_film_walls(observed, expected_walls)
    did_remove = int(np.count_nonzero(mesh.live) - np.count_nonzero(observed.live))
    if did_remove < 0:
        raise RuntimeError("Fluent added active cells during a coarsening-only pass")
    row["removed_active_cells"] = did_remove
    row["status"] = "COARSENED" if did_remove else "NO_CHANGE_AFTER_NATIVE_BALANCE"
    return after, row


def refine_interface(solver, work_dir, *, levels=2, buffer_layers=2, protect_walls=False,
                     method="hanging-node", coarsen=False, pre_refine_platform=False,
                     platform_radius=PLATFORM_RADIUS, interface_selector=primary_interface,
                     accepted_case=None, max_active_cells=None):
    """Refine the primary interface, with optional coarse recovery in remote cells.

    If the receipt requires a resume, the caller must rebuild the UDF topology
    on this exact saved pair before another physical step.
    """
    if levels not in (2, 3) or not 0 <= buffer_layers <= 8:
        raise ValueError("Use two or three levels and zero to eight buffer layers")
    if coarsen and not protect_walls:
        raise ValueError("Remote coarsening requires film wall protection")
    if pre_refine_platform and protect_walls:
        raise ValueError("Near-wall strips are created before wall-film state is established")
    work = Path(work_dir).resolve()
    work.mkdir(parents=True)
    initial_clock = native_clock(solver)
    settings = solver.settings
    adapt = settings.mesh.adapt
    set_choice(adapt.set.adaption_method, method)
    adapt.set.maximum_refinement_level.set_state(levels)
    adapt.geometry.reconstruct_geometry.set_state(False)
    adapt.manual_coarsening_criteria.set_state("none")
    adapt.manual_refinement_criteria.set_state("none")
    if accepted_case is None:
        case = snapshot(solver, work / "before_refinement.cas.h5", initial_clock)
    else:
        case = Path(accepted_case).resolve()
        if not case.is_file() or not same_clock(clock(paired(case)), initial_clock):
            raise RuntimeError("Adaptation requires the live accepted case/data at this physical clock")
    rows = []
    original_walls = wall_endpoints(read_mesh(case)) if protect_walls else {}
    for iteration in range(1, levels + 1):
        mesh = read_mesh(case)
        protected = wall_protection(mesh) if protect_walls else np.zeros(len(mesh.zones), dtype=bool)
        alpha = read_alpha(case, mesh)
        interface, _, _ = interface_selector(mesh, alpha)
        if not np.any(interface):
            raise RuntimeError("No primary VOF interface belongs to the pit")
        region = expand(interface, mesh.fluid_edges, buffer_layers)
        wall_extra = np.zeros(len(mesh.zones), dtype=bool)
        if pre_refine_platform:
            _, pit_strip = wall_strip(mesh, PIT_WALL)
            _, platform_strip = wall_strip(mesh, PLATFORM, platform_radius)
            fixed_strip = pit_strip | platform_strip
            wall_extra = fixed_strip & ~region
            region |= fixed_strip
        eligible = ~protected & (mesh.levels < levels)
        mark = region & eligible
        if not mark.any():
            break
        active_count = int(np.count_nonzero(mesh.live))
        if max_active_cells is not None and active_count + 3 * int(np.count_nonzero(mark)) > max_active_cells:
            raise RuntimeError(f"Projected moving refinement exceeds {max_active_cells} active cells")
        stage = stage_udm(paired(case), work / f"mark_{iteration:02d}.dat.h5", mesh, mark)
        settings.file.read_data(file_name=stage.as_posix())
        row = {"pass": iteration, "marked_active_cells": int(np.count_nonzero(mark)),
               "wall_strips_exclusive_marked_cells": int(np.count_nonzero(wall_extra & eligible)),
               "mark_register": mark_register(settings)}
        adapt.manual_refinement_criteria.set_state(REGISTER)
        adapt.list_adaption_cells()
        adapt.adapt_mesh()
        adapt.manual_refinement_criteria.set_state("none")
        case = snapshot(solver, work / f"level_pass_{iteration:02d}.cas.h5", initial_clock)
        new = read_mesh(case)
        new_active_count = int(np.count_nonzero(new.live))
        if max_active_cells is not None and new_active_count > max_active_cells:
            raise RuntimeError(f"Native moving refinement exceeds {max_active_cells} active cells")
        if new_active_count <= active_count:
            raise RuntimeError(f"Fluent did not refine any of {row['marked_active_cells']} marked cells")
        if protect_walls:
            check_film_walls(new, original_walls)
        row["readback"] = audit_mesh(case, interface_selector=interface_selector, platform_radius=platform_radius)
        rows.append(row)
    coarsening = None
    if coarsen:
        case, coarsening = try_coarsening(solver, work, case, initial_clock, buffer_layers, original_walls, interface_selector)
    solver.tui.mesh.check()
    return report(work / "refinement_receipt.json", {
        "case": str(case), "data": str(paired(case)), "clock": initial_clock, "method": method,
        "requested_level": levels, "buffer_layers": buffer_layers, "protect_walls": protect_walls,
        "pre_refine_platform": pre_refine_platform,
        "wall_strip_refinement": {
            "pit_min_axial_m": PIT_WALL_AXIAL_START,
            "platform_outer_radius_m": platform_radius,
            "fluid_neighbor_rings": WALL_STRIP_NEIGHBOR_RINGS,
        } if pre_refine_platform else None,
        "passes": rows, "coarsening": coarsening,
        "readback": audit_mesh(case, interface_selector=interface_selector, platform_radius=platform_radius),
        "requires_resume": bool(rows) or bool(coarsening and coarsening["marked_active_children"]),
    })
