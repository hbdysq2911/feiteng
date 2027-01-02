"""Single-host GUI benchmark and read-only offline comparison for CV4 AMR2."""
import argparse
import csv
import datetime as dt
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import re
import shutil
import socket
import statistics
import sys
import time
import uuid

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
POOL = ROOT / "benchmarks"
RANKS = (4, 8, 16, 24, 32, 48)
SCHEMA = "CV4-Bench-1"
SEED_DT = 9.2609056424845876e-9


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(x):
    return hashlib.sha256(json.dumps(x, sort_keys=True, allow_nan=False,
                                     separators=(",", ":")).encode()).hexdigest()


def load(p):
    return json.loads(p.read_bytes())


def write(p, obj):
    q = p.with_suffix(".tmp")
    q.write_text(json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf8")
    os.replace(q, p)


def input_pair(L, kind, fp):
    """Never accept a run directory or a roll slot as a live input."""
    base_dir = (ROOT / "base").resolve()
    check(base_dir.parent == ROOT, "Use a local base folder")
    stem = base_dir / kind
    for f in L.pair(stem):
        check(f.resolve().parent == base_dir and f.stat().st_nlink == 1,
              "Use separate copies of both input files")
    t, i = L.clock(L.pair(stem)[1])
    if kind == "reference200":
        # Immutable benchmark pair only. Never a user-supplied restart.
        m = dict(step=200, time_s=.1000112829485756, dt_s=1.5e-7, hash={'case': '1b91a813f1109f722ba665c9c2c3ff7509bdcc52920815695e8840818de3bdec', 'data': '978be903c3ce66c2d35ed82d4e43d1ef6f6fc3c25024e166acb7d4dd6bce90d6'})
    elif kind == "seeded":
        hashes = {k: fp["base/" + f.name] for k, f in zip(("case", "data"), L.pair(stem))}
        m = dict(step=i, time_s=t, dt_s=SEED_DT, hash=hashes)
        check(i == 100 and abs(t - .1) < 1e-12, "Not the heated/seeded pair")
    else:
        original = load(base_dir / "input.json")
        cfg = load(base_dir / "run_config.json")
        check(cfg["source"] == fp, "CV4 source, DLL or original seed differs")
        m = {k: original[k] for k in ("step", "time_s", "dt_s", "hash")}
        check(i >= 100 and t >= .1 - 1e-12, "Unheated input")
    check(1e-10 <= m["dt_s"] <= 150e-9, "Invalid step in input metadata")
    m["base"] = kind
    L.verify(base_dir, m)  # both SHA-256, clock, CV4 signature and wall history
    return stem, m


def resources(n, cfg):
    import psutil
    phys = psutil.cpu_count(logical=False)
    allowed = psutil.Process().cpu_affinity()
    disk = shutil.disk_usage(ROOT).free
    available = psutil.virtual_memory().available
    print(f"Host {socket.gethostname()}, physical cores {phys}, visible logical CPUs {len(allowed)}, "
          f"free RAM {available / 1e9:.1f} GB, free disk {disk / 1e9:.1f} GB")
    check(phys and n <= min(phys, len(allowed)), "Insufficient visible CPU resources. No launch.")
    # Preflight only. This floor cannot guarantee MPI high-water memory.
    required_ram = float(cfg.get("benchmark_min_ram_gb", 2.0 + .125 * n))
    check(math.isfinite(required_ram) and required_ram > 0 and available >= required_ram * 1.e9,
          "Not enough available memory for the preflight floor. No launch.")
    # 20 accepted steps have full pairs at the input and the end, plus history and session copies.
    check(disk >= (max(2., float(cfg["reserve_gb"])) + 1.) * 1e9,
          "Insufficient disk reserve plus 1 GB benchmark workspace")
    return dict(host=socket.gethostname(), cpu=platform.processor(), physical=phys,
                logical=psutil.cpu_count(), allowed=sorted(allowed), available=available, disk=disk)


def local_ranks(tr, n):
    text = tr.read_text(errors="ignore")
    rows = re.findall(r"(?m)^n(\d+)\*?\s+(\S+)", text)
    hosts = {h.lower().split(".")[0] for _, h in rows}
    local = socket.gethostname().lower().split(".")[0]
    check(len(rows) == n and sorted(int(i) for i, _ in rows) == list(range(n))
          and hosts == {local}, f"Expected {n} local ranks on {local}, found {rows}")


def statistics_for(d, start, steps):
    """Read only published, consecutive rows. Never infer wall time from cycle_s."""
    manifest = load(d / "current.json")
    state = manifest["progress100"]
    key = ("step", "time_s", "dt_s")
    check(all(state["start"][k] == start[k] for k in key), "Unexpected starting clock")
    head = state["head"]
    check(head["step"] == start["step"] + steps == manifest["step"],
          "Window did not reach the requested step and final paired snapshot")
    rows = []
    t = start["time_s"]
    chain = b""
    for i in range(start["step"] + 1, head["step"] + 1):
        raw = (d / "stats" / f"{i:08d}.json").read_bytes()
        row = json.loads(raw)
        chain = hashlib.sha256(chain + raw).digest()
        check(row["step"] == i and row["dt_s"] > 0 and
              abs(row["time_s"] - t - row["dt_s"]) < 1.e-13, "Non-consecutive row")
        rows.append(row)
        t = row["time_s"]
    check(state["digest"] == chain.hex() and all(rows[-1][k] == head[k] for k in key),
          "Accepted history digest or final clock differs")
    last = rows[-1]
    total = lambda k: math.fsum(x[k] for x in rows)
    result = dict(end_step=head["step"], end_s=t, physical_ms=(t - start["time_s"]) * 1e3,
                  iterations=total("iterations"), retries=total("retries"),
                  solve_s=total("solve_s"), record_s=total("record_s"),
                  snapshot_s=total("snapshot_s"), accepted_cycles_s=total("cycle_s"),
                  dt_min_ns=1e9*min(x["dt_s"] for x in rows), dt_max_ns=1e9*max(x["dt_s"] for x in rows),
                  peak_Co=max(x["joint_raw_Co"] for x in rows),
                  min_abs_Pa=min(x["pabs_min_Pa"] for x in rows),
                  film_int_kg=math.fsum(x["film"]*x["dt_s"] for x in rows),
                  macro_int_kg=math.fsum((x["evap"]-x["cond"])*x["dt_s"] for x in rows))
    for k in ("vapor_m3", "pit_outside_m3", "vapor_mass", "active_faces", "delta_max_m",
              "film", "Tw35_K", "Tw38_K", "Tw39_K", "attached", "detached"):
        result[k] = last[k]
    result['amr_s']=total('amr_s')
    result['peak_cells']=max(x['active_cells'] for x in rows)
    result['max_level']=max(x['amr_level'] for x in rows)
    return result


def measure(L, d, cfg, n, base, meta, steps, report):
    """Wrap confirmation and events locally. No changes to simulation control or stored hooks."""
    original_prompt, original_event = L.user_ready, L.write_event
    clock = {}

    def prompt(*args, **kwargs):
        clock["prompt"] = time.perf_counter()
        ok = L.message(
            f"服务器独立测速，{n} 个本机进程，最多 {steps} 个已接受步。\n"
            f"起点为第 {meta['step']} 步，植核后 {(meta['time_s']-.1)*1000:.9f} ms。\n"
            "检查 GUI 后点击确定开始。取消会退出，不推进。\n"
            "请勿调整工况或点击 Calculate。测速不使用正式算例的 Pause.cmd。\n"
            f"输出目录\n{d}", "DoubleB6 | Benchmark", 1 | 0x40) == 1
        clock["confirmed"] = time.perf_counter()
        return ok

    def event(folder, kind, **kw):
        original_event(folder, kind, **kw)
        if kind == "ready":
            local_ranks(d / "sessions" / kw["session"] / "native.trn", n)
        if kind == "window":
            clock["commit"] = time.perf_counter()
            clock["step"] = kw["end"]
            clock["inner_s"] = kw["elapsed_s"]

    L.user_ready, L.write_event = prompt, event
    tic = time.perf_counter()
    try:
        status = L.run(d, cfg, n, True, fresh=True, base=base, dt=meta["dt_s"], local_steps=steps)
    finally:
        end = time.perf_counter()
        L.user_ready, L.write_event = original_prompt, original_event
    report["status"] = status
    if status != "target":
        return
    check(clock.get("step") == meta["step"] + steps, "Short window: no matched final event")
    L.verify(d, load(d / "current.json"))
    check(L.together(d / "checkpoints/input") == meta["hash"], "Input changed during launch")
    actual = load(d / "run_config.json")
    check(actual["threads"] == n and actual["gui"] and actual["settings"] == cfg,
          "Wrong run configuration")
    controls = []
    for p in sorted((d / "sessions").glob("*/effective.json")):
        z = load(p)
        check(z["nodes"] == n, "Wrong rank count")
        controls.append({k:z[k] for k in ("methods", "controls", "temperature_relax")})
    check(controls and all(x == controls[0] for x in controls), "Effective controls changed")
    metrics = statistics_for(d, meta, steps)
    metrics["window_s"] = clock["commit"] - clock["confirmed"]
    metrics["total_s"] = end - tic - (clock["confirmed"] - clock["prompt"])
    metrics["raw_elapsed_s"] = end - tic
    if meta["step"] == 200 and steps == 100 and not metrics["retries"]:
        metrics["inner_100_s"] = clock["inner_s"]
        metrics["inner_20ms_days"] = clock["inner_s"] / metrics["physical_ms"] * 20 / 86400
    metrics["wall_s_per_ms"] = metrics["window_s"] / metrics["physical_ms"]
    metrics["total_s_per_ms"] = metrics["total_s"] / metrics["physical_ms"]
    report.update(metrics=metrics, effective=controls[0], solver=actual["fluent"],
                  scripts=actual["scripts"], verified=True)


def run(args):
    import msvcrt
    import launch100 as L
    n = args.processes or int(input("Processes 4 / 8 / 16 / 24 / 32 / 48 [8]: ").strip() or "8")
    check(n in RANKS, "Unsupported rank count")
    with (ROOT / "run.lock").open("a+b") as lock:
        lock.seek(0)
        msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        cfg = load(ROOT / "settings.json")
        import amr
        amr.config(cfg)
        cfg["server_processes"] = n
        if args.base == "reference200":
            cfg["temperature_relax"] = 1.0
            print("Reference test only. Temperature relaxation = 1.00; production settings unchanged.")
        fp = L.provenance()
        base, m = input_pair(L, args.base, fp)
        check(m["time_s"] < .1 + float(cfg["target_age_ms"]) * .001, "Already at target")
        hw = resources(n, cfg)
        print(f"Verified {base} step {m['step']} t={m['time_s']:.16g} s, dt={m['dt_s']:.8g} s")
        print(f"Proposed: {n} local ranks | {args.steps} steps | omega={cfg.get('temperature_relax')}")
        if args.inspect:
            print("Offline inspection only. Fluent not launched.")
            return
        print("Use ONE machine. Confirm dedicated cores, license, enough RAM and no overlapping benchmark.")
        owned = input("Enter the physical cores reserved for this series (blank cancels): ").strip()
        if not owned:
            return
        check(n <= int(owned) <= hw["physical"], "Insufficient or invalid allocation")
        hw["reserved"] = int(owned)
        if input(f"Type GUI to open Fluent with {n} ranks (anything else cancels): ").strip() != "GUI":
            return
        L.which()
        d = POOL / (time.strftime("%Y%m%d_%H%M%S") + f"_n{n}_" + uuid.uuid4().hex[:6])
        d.mkdir(parents=True)
        report = dict(schema=SCHEMA, status="started", verified=False, name=d.name,
                      utc=dt.datetime.now(dt.timezone.utc).isoformat(), processes=n,
                      steps=args.steps, start=m, config=cfg, fp=fp, hardware=hw, tag=args.tag)
        target = d / "benchmark.json"
        write(target, report)
        print("Benchmark output", d, flush=True)
        try:
            measure(L, d, cfg, n, base, m, args.steps, report)
        except BaseException as exc:
            report.update(status="failed", error=str(exc), verified=False)
            raise
        finally:
            write(target, report)
        print("Status", report["status"], report.get("metrics", {}))


def group_key(report):
    # Different step counts, machines, fork clocks or effective controls cannot share a speedup.
    hw = report["hardware"]
    key = dict(schema=report["schema"], start=report["start"], steps=report["steps"],
               end_ps=round(report["metrics"]["end_s"] * 1e12), tag=report["tag"],
               machine={k:hw[k] for k in ("host", "cpu", "physical", "logical", "reserved")},
               settings={k:v for k,v in report["config"].items() if k != "server_processes"},
               fp=report["fp"], effective=report["effective"], solver=report["solver"],
               scripts=report["scripts"])
    return digest(key)[:16]


def table(path, rows, fallback):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8-sig") as f:
        keys = list(dict.fromkeys(k for row in rows for k in row)) or fallback
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def compare(pool, out):
    details, grouped, rejected = [], {}, []
    for p in sorted(pool.glob("*/benchmark.json")):
        try:
            record = load(p)
            check(record["schema"] == SCHEMA and record["status"] == "target"
                  and record["verified"], "Incomplete run: " + str(record["status"]))
            key, n = group_key(record), record["processes"]
            m, a = record["metrics"], record["start"]
            check(n in RANKS and m["end_step"] == a["step"] + record["steps"]
                  and 0 < m["window_s"] <= m["total_s"] and m["physical_ms"] > 0
                  and abs(m["physical_ms"] - (m["end_s"]-a["time_s"])*1e3) < 1.e-10
                  and math.isclose(m["wall_s_per_ms"], m["window_s"]/m["physical_ms"])
                  and math.isclose(m["total_s_per_ms"], m["total_s"]/m["physical_ms"]),
                  "Invalid duration or steps")
            details.append(dict(group=key, name=p.parent.name, processes=n, steps=record["steps"],
                                start_step=a["step"], start_s=a["time_s"], **m))
            grouped.setdefault(key, {}).setdefault(n, []).append(m)
        except (ValueError, KeyError, OSError, TypeError) as exc:
            rejected.append(dict(name=p.parent.name, reason=str(exc)))
    summary = []
    for key, ranks in sorted(grouped.items()):
        med = lambda n, k: statistics.median(row[k] for row in ranks[n])
        for n in sorted(ranks):
            rate = med(n, "wall_s_per_ms")
            total = med(n, "total_s_per_ms")
            speedup = med(8, "wall_s_per_ms") / rate if 8 in ranks and n != 8 else ""
            summary.append(dict(group=key, processes=n, repeats=len(ranks[n]),
                                median_wall_s_per_ms=rate, median_total_s_per_ms=total,
                                speedup_vs_8=speedup, seconds_per_ms_goal_20ms_7days=30240,
                                short_window_below_goal=rate <= 30240))
            print(f"{key} n={n:>2} repeats={len(ranks[n])} window={rate:.2f} s/ms "
                  f"total={total:.2f} s/ms, vs 8: {speedup if speedup else '--'}")
    table(out / "bench_details.csv", details, ["group","name","processes"])
    table(out / "bench_groups.csv", summary, ["group","processes","repeats","median_wall_s_per_ms",
                                             "median_total_s_per_ms","speedup_vs_8"])
    table(out / "bench_excluded.csv", rejected, ["name","reason"])
    if not details:
        print("No completed comparable benchmark. No speedup is available.")
    print("Accepted", len(details), "Excluded", len(rejected), "Output", out)
    return summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="mode", required=True)
    q = sub.add_parser("run")
    q.add_argument("--processes", type=int, choices=RANKS)
    q.add_argument("--steps", type=int, default=20)
    q.add_argument("--base", choices=("seeded", "input", "reference200"), default="seeded")
    q.add_argument("--tag", default="fixed")
    q.add_argument("--inspect", action="store_true")
    q = sub.add_parser("compare")
    q.add_argument("--pool", type=Path, default=POOL)
    q.add_argument("--out", type=Path, default=POOL)
    args = p.parse_args()
    if args.mode == "compare":
        compare(args.pool, args.out)
    else:
        check(args.steps > 0, "Positive step count required")
        run(args)


if __name__ == "__main__":
    main()
