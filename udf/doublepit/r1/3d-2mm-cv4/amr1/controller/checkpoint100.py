"""CV4 restart ledger. Single writer under launch.py's run lock.

The top level of current.json always names a verified, complete Fluent pair.
progress100.head is the most recent accepted *statistic*, not a data file.
After opening an existing run, take each step in cp.replay at its recorded
dt_s and call check_replay(expected, take(...)) without committing new rows.
Mismatch is fatal for this branch. Fork from cp.anchor via the launcher's seed
to pursue a different trajectory. All paths below are within the run folder.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path
import time
import uuid
import warnings

_PHASE = 100
_STAMP = ("step", "time_s", "dt_s")
_PAIR = ("base", *_STAMP, "hash")


class RestartError(RuntimeError):
    pass


class ReplayMismatch(RestartError):
    pass


class ReplayDrift(ReplayMismatch):
    # Only a verified input and successfully collected, numerically different
    # replay may be recomputed. File, source, clock or hook errors stop.
    pass


def _require(test, reason):
    if not test:
        raise RestartError(reason)


def due(step, extra=False):
    """Step 100 is the heated input. The first scheduled write is step 200."""
    return bool(extra or (step > _PHASE and (step - _PHASE) % 100 == 0))


def _pick(obj, keys):
    return {k: obj[k] for k in keys}


def _load(path):
    return json.loads(path.read_bytes())


def _write(path, obj):
    data = json.dumps(obj, allow_nan=False, ensure_ascii=False, indent=2).encode()
    tmp = path.with_suffix(path.suffix + ".writing")
    with tmp.open("wb") as out:
        out.write(data)
        out.flush()
        os.fsync(out.fileno())
    os.replace(tmp, path)
    return data


def _hash(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def _files(base):
    return [Path(str(base) + ext) for ext in (".cas.h5", ".dat.h5")]


def _clock(row, prev):
    step, t, dt = (row[k] for k in _STAMP)
    _require(isinstance(step, int) and step == prev["step"] + 1,
             f"Non-consecutive acceptance: {prev['step']} -> {step}")
    _require(math.isfinite(dt) and dt > 0 and t > prev["time_s"] and
             abs(t - prev["time_s"] - dt) < 1e-13, f"Bad clock at {step}")


def check_replay(expected, actual):
    """Compare trace observables from engine.take. Timing and rank IDs may differ."""
    strict = ("active_cells", "amr_level", "step", "attached", "detached", "patches", "degenerate")
    required = ("time_s", "dt_s", "evap", "cond", "raw_evap", "raw_cond", "film",
                "vapor_mass", "pabs_min_Pa", "joint_raw_Co", "net_raw_volume_fraction",
                "source_shadow_0p5_s", "largest", "total50")
    extra = ("vapor_m3", "pit_outside_m3", "pmax_Pa", "umax_m_s", "fluid_Tmin_K",
             "fluid_Tmax_K", "Cu_Tmin_K", "Cu_Tmax_K", "delta_max_m", "film_kg",
             "covered_area_m2", "film_evap_cum_kg", "Qfilm_W", "active_faces",
             "Tw35_K", "Tw38_K", "Tw39_K")
    for k in (*strict, *required, *(f for f in extra if f in actual or f in expected)):
        a, b = expected.get(k), actual.get(k)
        ok = a is not None and b is not None and math.isfinite(a) and math.isfinite(b)
        if ok and k in strict:
            ok = a == b
        elif ok and k in ("time_s", "dt_s"):
            ok = abs(a - b) < (1e-13 if k == "time_s" else 1e-18)
        elif ok:
            ok = math.isclose(a, b, rel_tol=1e-7, abs_tol=1e-24)
        if not ok:
            raise ReplayDrift(f"Replay mismatch at {expected.get('step')} {k}: "
                                 f"{a!r} vs {b!r}. Stop or fork from the verified pair.")
    return True


class Checkpoints:
    def __init__(self, d, verify):
        self.d = d = Path(d).resolve()
        self._verify = verify
        self._current = d / "current.json"
        m = _load(self._current)
        old = _pick(m, _PAIR)
        if m.get("amr_done"):old["amr_done"]=True
        state = m.get("progress100")
        if state is None:
            _require(old["base"] == "checkpoints/input",
                     "Existing legacy run: seed a fresh branch from its verified pair")
            state = dict(start=_pick(old, _STAMP), head=_pick(old, _STAMP),
                         last_slot=None, digest="", previous=None)
        self._start = state["start"]
        self._slot = state["last_slot"]
        self._previous = state["previous"]
        self._digest = state["digest"]
        self.head = state["head"]
        self.step = self.head["step"]
        _require(self._start["step"] >= _PHASE and self._start["step"] <= old["step"] <= self.step,
                 "Checkpoint outside branch")
        try:
            self._verified(old)
            self.anchor = old
        except Exception as exc:
            if not self._previous:
                raise
            _require(self._start["step"] <= self._previous["step"] <= old["step"],
                     "Invalid fallback pair")
            _require(not old.get("amr_done") or self.step == old["step"],
                     "Cannot replay post-AMR history from the pre-AMR mesh. Fork the verified previous pair via Restore_Checkpoint.cmd.")
            self._verified(self._previous)
            self.anchor = self._previous
            self._previous = None
            warnings.warn(f"Checkpoint {old['step']} failed verification ({exc}). "
                          f"Use verified step {self.anchor['step']} and replay through {self.step}.")
        # After a failed slot, never choose the surviving slot as the next target.
        if self.anchor["base"] in ("rolling/slot0", "rolling/slot1"):
            self._slot = int(self.anchor["base"][-1])
        self.rows = []
        prev = self._start
        digest = ""
        for i in range(prev["step"] + 1, self.step + 1):
            raw = self._stat(i).read_bytes()
            digest = hashlib.sha256(bytes.fromhex(digest) + raw).hexdigest()
            row = json.loads(raw)
            _clock(row, prev)
            self._outputs(i)
            self.rows.append(row)
            prev = row
        _require(digest == self._digest and _pick(prev, _STAMP) == self.head,
                 "Accepted records do not match current.json")
        idx = self.anchor["step"] - self._start["step"]
        anchor_clock = self.rows[idx - 1] if idx else self._start
        _require(_pick(anchor_clock, _STAMP) == _pick(self.anchor, _STAMP),
                 "History clock and restart pair differ")
        # Keep output from an interrupted, unpublished attempt out of the next step.
        self._preserve_unpublished()

    @property
    def replay(self):
        return self.rows[self.anchor["step"] - self._start["step"]:]

    def _verified(self, meta):
        p = (self.d / meta["base"]).resolve()
        _require(p.is_relative_to(self.d), "Checkpoint outside run")
        self._verify(self.d, meta)  # launch.verify checks both hashes, clock and wall UDM.

    def _stat(self, step):
        return self.d / "stats" / f"{step:08d}.json"

    def _outputs(self, step):
        for folder, suffix, period in (("wall", "npz", 1), ("fields", "npz", 100),
                                       ("frames", "png", 10)):
            if (step - _PHASE) % period == 0:
                p = self.d / folder / f"{step:08d}.{suffix}"
                _require(p.is_file() and p.stat().st_size > 0, f"Missing output {p}")

    def _preserve_unpublished(self):
        step = self.step + 1
        # A single writer can leave at most one uncommitted step.
        _require(not self._stat(step + 1).exists(), "More than one unpublished step. Inspect run.")
        paths = [self._stat(step), *(self.d / folder / f"{step:08d}.{ext}"
                  for folder, ext in (("wall", "npz"), ("fields", "npz"), ("frames", "png")))]
        keep = self.d / "interrupted" / uuid.uuid4().hex
        for p in paths:
            if p.exists():
                keep.mkdir(parents=True, exist_ok=True)
                os.replace(p, keep / (p.parent.name + "-" + p.name))
        if keep.exists():
            warnings.warn(f"Preserved unpublished output from step {step} at {keep}")

    def _install(self, temp, row, permanent):
        step = row["step"]
        src = Path(temp).resolve()
        _require(src.is_relative_to(self.d) and
                 not src.is_relative_to(self.d / "rolling") and
                 not src.is_relative_to(self.d / "checkpoints"), "Not a pending pair")
        slot = self._slot
        if permanent:
            name = f"checkpoints/step{step:08d}"
            if any(p.exists() for p in _files(self.d / name)):
                name += "_" + uuid.uuid4().hex[:12]  # Preserve any previous uncommitted pair.
        else:
            slot = 1 if slot == 0 else 0
            name = f"rolling/slot{slot}"
        _require(name != self.anchor["base"], "Cannot replace active checkpoint")
        files = _files(src)
        hashes = dict(zip(("case", "data"), map(_hash, files)))
        meta = dict(base=name, **_pick(row, _STAMP), hash=hashes)
        for source, target in zip(files, _files(self.d / name)):
            os.replace(source, target)
        self._verified(meta)
        return meta, slot

    def _publish(self, new, slot, head, digest, permanent):
        prev = self.anchor if new != self.anchor else self._previous
        state = dict(start=self._start, head=head, digest=digest, last_slot=slot, previous=prev)
        if new != self.anchor:
            _write(self.d / "previous.json", self.anchor)
            if permanent:
                _write((self.d / new["base"]).with_suffix(".json"), new)
        # Single visibility boundary. Failed writes cannot advance the accepted head.
        _write(self._current, dict(new, progress100=state))
        self._previous, self._slot, self.anchor = prev, slot, new
        self.head, self.step, self._digest = head, head["step"], digest

    def commit(self, temp, row, started, extra=False):
        """Call after wall/fields/frames were written. temp is a suffix-less base or None."""
        _clock(row, self.head)
        step = row["step"]
        self._outputs(step)
        _require(not self._stat(step).exists(), "Step already exists. Reopen ledger.")
        _require((temp is not None) == due(step, extra), f"Wrong snapshot cadence at {step}")
        permanent = bool(extra or (step - _PHASE) % 1000 == 0)
        new, slot = self.anchor, self._slot
        if temp is not None:
            new, slot = self._install(temp, row, permanent)
        row.update(archive=permanent, cycle_s=time.perf_counter() - started)
        raw = _write(self._stat(step), row)
        digest = hashlib.sha256(bytes.fromhex(self._digest) + raw).hexdigest()
        self._publish(new, slot, _pick(row, _STAMP), digest, permanent)
        self.rows.append(row)
        return self.anchor

    def save_mesh(self,temp,done=False):
        new,slot=self._install(temp,self.head,False)
        if done:new["amr_done"]=True
        self._publish(new,slot,self.head,self._digest,False)

    def save_now(self, temp):
        """Pause between accepted steps. Preserve a full pair without duplicating stats."""
        _require(self.step > self._start["step"], "Seed is already on disk")
        new, slot = self._install(temp, self.head, True)
        self._publish(new, slot, self.head, self._digest, True)
        return self.anchor
