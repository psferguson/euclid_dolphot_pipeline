"""``edv-run-field``: run the whole pipeline of a config, restartable, with a plan / dry run and download-volume check.

Stages (canonical order; ``--steps`` picks a subset)
  select   TAP queries -> frames csv, mosaics csv, MER catalogue keys      (skipped if the three files exist)
  patches  patch layout -> patches.csv                                      (skipped if it exists)
  fetch    mosaics of the patch tiles, frames (of --depth), MER catalogues  (existing files are skipped)
  prep     stage A                                                          (frames with a chips.json marker are skipped)
  queue    stage B, all patches/depths/bands                                (patches with DONE are skipped)
  merge    one catalogue per depth                                          (skipped if newer than every DONE marker)
fetch, prep and queue are started together as separate processes (prep waits for the download via the fetch log, the queue
starts a patch when its frames and mosaic are ready, or waits for all of stage A if ``queue.wait_for_stage_a``). Core use
while they overlap = prep_nproc x sky_threads + jobs x threads (local scheduler).
With ``stream.enabled`` (or ``--chunked``) fetch+prep+queue are replaced by the chunked streaming loop (stream.py).
Every stage writes ``<work>/<stage>.log`` (work = parent of paths.chips_dir).
"""
from __future__ import annotations

import glob
import os
import subprocess
import sys
import time

import numpy as np
import pandas as pd

from . import frames as F
from .config import load_config
from .stream import GB_NISP, GB_VIS, frame_gb

ORDER = ["select", "patches", "fetch", "prep", "queue", "merge"]
MOSAIC_GB, MER_GB = 1.5, 0.18


def _need_csvs(cfg):
    files = [cfg.frame_sets[0].frames_csv, cfg.mosaics_csv] + ([cfg.mer_keys_csv] if cfg.mer.get("fits_glob") else [])
    return files


def plan(cfg, depths):
    """Gather the numbers for the plan; queries TAP (in memory, nothing written) if the tables do not exist yet."""
    info = {"notes": []}
    if os.path.exists(cfg.frame_sets[0].frames_csv):
        fr_all = F.load_frames(cfg)
    else:
        fr_all, rad = F.select_frame_table(cfg)
        fr_all["set"], fr_all["raw_dir"] = cfg.frame_sets[0].name, cfg.frame_sets[0].raw_dir
        info["notes"].append("frames table not written yet: selection computed from TAP in memory")
    if os.path.exists(cfg.mosaics_csv):
        mos = pd.read_csv(cfg.mosaics_csv)
        mos = F.filter_tiling(mos, cfg.mosaic_tiling)
    else:
        mos = F.select_mosaic_table(cfg, F.tap_radius(cfg))
    if os.path.exists(cfg.patches_csv):
        pat = pd.read_csv(cfg.patches_csv)
    else:
        from .patches import build_layout
        pat = build_layout(cfg, fr_all if cfg.region.get("require_vis_coverage") else None, verbose=False, mosaics=mos)
        info["notes"].append("patch layout computed in memory (patches.csv not written yet)")
    info.update(frames_all=fr_all, mosaics=mos, patches=pat)
    return info


def frames_of(cfg, fr_all, depths):
    obs = [cfg.depths[d].observations for d in depths]
    if all(o is not None for o in obs):
        fr_all = fr_all[fr_all.observation_id.isin({x for o in obs for x in o})]
    return fr_all.drop_duplicates("file_name")


def volumes(cfg, info, depths):
    fr = frames_of(cfg, info["frames_all"], depths)
    present = np.array([os.path.exists(f"{rd}/{f}") or os.path.exists(f"{cfg.chips_dir}/{f.replace('.fits', '.chips.json')}")
                        for f, rd in zip(fr.file_name, fr.raw_dir)])
    gb = np.array([frame_gb(f) for f in fr.file_name])
    tiles = info["patches"].drop_duplicates("mosaic")
    nm = sum(not os.path.exists(f"{cfg.mosaic_dir}/{m}") for m in tiles.mosaic)
    nmer = len(info["mosaics"])
    return dict(n_vis=int((gb == GB_VIS).sum()), n_nisp=int((gb == GB_NISP).sum()), n_missing=int((~present).sum()),
                gb_frames_all=float(gb.sum()), gb_frames_dl=float(gb[~present].sum()), n_mosaics=nm,
                gb_mosaics=nm * MOSAIC_GB, n_mer=nmer, gb_mer=nmer * MER_GB, nframes=len(fr))


def print_plan(cfg, info, depths, steps, chunked):
    v = volumes(cfg, info, depths)
    pat = info["patches"]
    c = cfg.cores
    print(f"field {cfg.name}: centre ({cfg.ra0}, {cfg.dec0}), region {cfg.region['kind']}, root {cfg.root}")
    for n in info["notes"]:
        print("  note:", n)
    print(f"  depths: " + "; ".join(f"{d} ({'all' if cfg.depths[d].observations is None else len(cfg.depths[d].observations)} obs)"
                                   for d in depths))
    print(f"  frames: {v['nframes']} ({v['n_vis']} VIS x {GB_VIS} GB + {v['n_nisp']} NISP x {GB_NISP} GB = {v['gb_frames_all']:.0f} GB); "
          f"{v['n_missing']} not on disk yet")
    nroles = len(cfg.roles)
    print(f"  patches: {len(pat)} in {pat.tile.nunique()} tiles; tasks: {len(pat) * nroles * len(depths)} "
          f"({' + '.join(cfg.roles)} per depth)")
    dl = v["gb_frames_dl"] + v["gb_mosaics"] + v["gb_mer"]
    print(f"  estimated download: frames {v['gb_frames_dl']:.0f} GB + {v['n_mosaics']} mosaics {v['gb_mosaics']:.0f} GB + "
          f"{v['n_mer']} MER catalogues {v['gb_mer']:.0f} GB = {dl:.0f} GB")
    chips = v["gb_frames_all"]
    if chunked:
        from .stream import make_chunks
        sc = {"max_raw_gb": None, **cfg.stream}
        ch = make_chunks(pat, sc.get("chunk", "tile"))
        print(f"  chunked streaming: {len(ch)} chunks (max {max(map(len, ch))} patches); disk cap max_raw_gb = {sc['max_raw_gb']} "
              f"(raw + chips estimate; peak needs at least one chunk's frames, see docs/gotchas.md)")
    else:
        print(f"  disk needed: raw {v['gb_frames_all']:.0f} GB + chip pool ~{chips:.0f} GB (chips ~ same as raw) + mosaics "
              f"+ MER = ~{v['gb_frames_all'] + chips + v['gb_mosaics'] + v['gb_mer']:.0f} GB, + {int(c['prep_nproc'])} x {GB_VIS} GB "
              f"transient during stage A; patch outputs ~20 MB/patch/band")
    sc = cfg.scheduler
    print(f"  cores: stage A {c['prep_nproc']} x {c['sky_threads']} = {int(c['prep_nproc']) * int(c['sky_threads'])}; stage B "
          f"scheduler {sc.get('kind', 'local')}: " + (f"{c['jobs']} jobs x {c['threads']} threads = {int(c['jobs']) * int(c['threads'])}"
          if sc.get("kind", "local") == "local" else f"request_cpus {sc.get('request_cpus', c['threads'])} per job")
          + f"; overlap: queue.wait_for_stage_a = {cfg.queue.get('wait_for_stage_a')}")
    cost = cost_estimate(cfg, len(pat), depths)
    print("  " + cost["text"].replace("\n", "\n  "))
    print("  stages: " + ", ".join(f"{s}[{status(cfg, s, depths)}]" for s in steps))
    return v, dl


def cost_estimate(cfg, npatch, depths=None):
    """Core-hour estimate from ``cost:`` (config.DEFAULT_COST). Returns a dict with the numbers and a text block."""
    depths = list(depths or cfg.depths)
    c = cfg.cost
    tp = cfg.two_pass
    two = bool(tp.get("enabled"))
    if not two:
        mode, p1 = "single pass", 0.0
    elif tp.get("pass1_from"):
        mode, p1 = "two pass, pass 1 linked from an existing single-pass run (already paid)", 0.0
    elif tp.get("pass1_overrides"):
        mode, p1 = f"two pass, lean pass 1 in the same task ({tp['pass1_overrides']})", float(c["pass1_lean_frac"])
    else:
        mode, p1 = "two pass, standard pass 1 in the same task", 1.0
    nforced = len(cfg.forced_roles)
    prep = 0.0 if (two and tp.get("pass1_from")) else c["prep_core_h"]       # linked: chips already prepped
    per = prep + c["visj_core_h"] * (1 + p1) + c["forced_core_h"] * nforced
    single = c["prep_core_h"] + c["visj_core_h"] + c["forced_core_h"] * nforced
    tot = per * npatch * len(depths)
    out = dict(mode=mode, core_h_per_patch=per, core_h=tot, ratio_to_single=per / single)
    try:
        from .region import make_region
        area = make_region(cfg).area_deg2()
        out["area_deg2"] = area
        atxt = f"region area {area:.2f} deg2 ({npatch / area:.0f} patches/deg2; ~{tot / len(depths) / area:.0f} core-h/deg2)"
    except Exception:
        atxt = "region area n/a"
    lines = [f"cost model ({mode}): {per:.1f} core-h/patch = prep {prep:g} + VIS+J {c['visj_core_h']} x "
             f"(1 + pass-1 {p1:g}) + {nforced} forced x {c['forced_core_h']}  ({per / single:.2f}x single pass)",
             f"estimated total {tot:.0f} core-h for {npatch} patches x {len(depths)} depth(s); {atxt}"]
    if cfg.scheduler.get("kind", "local") == "local":
        ncore = int(cfg.cores["jobs"]) * int(cfg.cores["threads"])
        lines.append(f"at {cfg.cores['jobs']} x {cfg.cores['threads']} = {ncore} cores: ~{tot / ncore:.0f} h wall "
                     f"(~{tot / ncore / 24:.1f} d); DOLPHOT scales poorly with threads, so more jobs x fewer threads is cheaper")
    if two:
        lines.append("two-pass extras: ~2 % of patches fall back to single pass (Ret II 4/238, Eri VI 1/232), each costing one "
                     "more VIS+J run when pass 1 was lean")
    out["text"] = "\n".join(lines)
    return out


def print_patches(cfg, pat):
    """Patch list (with phi1, phi2 for strips)."""
    cols = ["name", "tile", "ra", "dec", "r_deg"] + (["region_frac"] if "region_frac" in pat else [])
    p = pat[cols].copy()
    if cfg.region.get("kind") == "strip":
        from .region import make_region
        p["phi1"], p["phi2"] = make_region(cfg).frame.to_phi(p.ra.values, p.dec.values)
    print(p.round(4).to_string(index=False))


def status(cfg, stage, depths):
    if stage == "select":
        return "done" if all(os.path.exists(f) for f in _need_csvs(cfg)) else "todo"
    if stage == "patches":
        return "done" if os.path.exists(cfg.patches_csv) else "todo"
    if stage == "merge":
        return "done" if all(_merged(cfg, d) for d in depths) else "todo"
    if os.path.exists(cfg.patches_csv) and stage == "queue":
        import pandas as pd
        n = len(pd.read_csv(cfg.patches_csv))
        from .run_patch import role_dir                 # only this config's roles: a shared work dir may hold others
        dirs = [f"{cfg.depths[d].work_dir}/{role_dir(r)}" for d in depths for r in cfg.roles]
        nd = sum(len(glob.glob(f"{x}/*/DONE")) for x in dirs)
        ng = sum(len(glob.glob(f"{x}/*/GAVEUP")) for x in dirs)
        return f"{nd}/{n * len(cfg.roles) * len(depths)} tasks done" + (f", {ng} gave up" if ng else "")
    if stage == "prep":
        return f"{len(glob.glob(cfg.chips_dir + '/*.chips.json'))} frames prepped"
    return "run"


def _merged(cfg, d):
    out = cfg.out_parquet(d)
    dones = glob.glob(f"{cfg.depths[d].work_dir}/patches*/*/DONE")
    return os.path.exists(out) and bool(dones) and os.path.getmtime(out) > max(os.path.getmtime(p) for p in dones)


class Tee:
    def __init__(self, *fs):
        self.fs = fs

    def write(self, s):
        for f in self.fs:
            f.write(s)
            f.flush()

    def flush(self):
        for f in self.fs:
            f.flush()


def _spawn(cfg, stage, args, logname=None):
    os.makedirs(cfg.work_dir, exist_ok=True)
    log = os.path.join(cfg.work_dir, f"{logname or stage}.log")
    lg = open(log, "a")
    lg.write(f"\n===== {time.strftime('%Y-%m-%d %H:%M:%S')} {stage} {' '.join(args)}\n")
    lg.flush()
    p = subprocess.Popen([sys.executable, "-W", "ignore", "-m", "euclid_dolphot", stage, "--config", cfg.path] + args,
                         stdout=lg, stderr=subprocess.STDOUT)
    print(f"{time.strftime('%H:%M:%S')} started {stage} (pid {p.pid}), log {log}", flush=True)
    return p


def _wait(procs, cfg, depths, every=300):
    t0 = time.time()
    last = 0
    while any(p.poll() is None for _, p in procs):
        time.sleep(5)
        for n, p in procs:
            if p.poll() is not None and p.returncode != 0:
                for _, q in procs:
                    if q.poll() is None:
                        q.terminate()
                raise SystemExit(f"stage {n} failed (rc {p.returncode}); see {cfg.work_dir}/{n}.log")
        if time.time() - last > every:
            last = time.time()
            print(f"{time.strftime('%H:%M:%S')} running: " + "; ".join(f"{n}[{status(cfg, n, depths)}]"
                  for n, p in procs if p.poll() is None), flush=True)
    for n, p in procs:
        if p.returncode != 0:
            raise SystemExit(f"stage {n} failed (rc {p.returncode}); see {cfg.work_dir}/{n}.log")
        print(f"{time.strftime('%H:%M:%S')} {n} finished", flush=True)


def run_field(cfg, steps=None, depth=None, dry_run=False, yes=False, chunked=False, list_patches=False):
    depths = [depth] if depth else list(cfg.depths)
    if depth and depth not in cfg.depths:
        raise SystemExit(f"unknown depth {depth}; config has {list(cfg.depths)}")
    chunked = chunked or bool(cfg.stream.get("enabled"))
    if chunked:
        cfg.stream = {**cfg.stream, "enabled": True}
    steps = [s for s in ORDER if steps is None or s in steps]
    unknown = set(steps or []) - set(ORDER)
    if unknown:
        raise SystemExit(f"unknown steps {unknown}; choose from {ORDER}")
    info = plan(cfg, depths)
    v, dl = print_plan(cfg, info, depths, steps, chunked)
    if list_patches:
        print_patches(cfg, info["patches"])
    if dry_run:
        print("dry run: nothing done.")
        return
    if "fetch" in steps or chunked:
        if dl > 0 and not yes:
            if not sys.stdin.isatty():
                raise SystemExit("not a terminal: pass --yes to confirm the download")
            if input(f"Download ~{dl:.0f} GB and process? [y/N] ").strip().lower() not in ("y", "yes"):
                raise SystemExit("aborted")
    os.makedirs(cfg.work_dir, exist_ok=True)
    if "select" in steps and status(cfg, "select", depths) != "done":
        _wait([("select", _spawn(cfg, "select-frames", ["--mosaics", "--mer"], "select"))], cfg, depths)
    if "patches" in steps and status(cfg, "patches", depths) != "done":
        _wait([("patches", _spawn(cfg, "patches", [], "patches"))], cfg, depths)
    dargs = ["--depth", depth] if depth else []
    if chunked:
        from .stream import Streamer
        if any(s in steps for s in ("fetch", "prep", "queue")):
            log = open(os.path.join(cfg.work_dir, "stream.log"), "a")
            old = sys.stdout
            sys.stdout = Tee(old, log)
            try:
                if cfg.mer.get("fits_glob") and "fetch" in steps:
                    _wait([("fetch_mer", _spawn(cfg, "fetch", ["--mer"], "fetch_mer"))], cfg, depths)
                Streamer(cfg, depths).run()
            finally:
                sys.stdout = old
    else:
        procs = []
        if "fetch" in steps:
            chain = ("set -e; " + " ; ".join(
                f"{sys.executable} -W ignore -m euclid_dolphot fetch --config {cfg.path} {a}"
                for a in (["--mosaics"] + [" ".join(dargs)] + (["--mer"] if cfg.mer.get("fits_glob") else []))))
            os.makedirs(cfg.work_dir, exist_ok=True)
            lg = open(os.path.join(cfg.work_dir, "fetch.log"), "a")
            lg.write(f"\n===== {time.strftime('%Y-%m-%d %H:%M:%S')} fetch\n")
            lg.flush()
            procs.append(("fetch", subprocess.Popen(chain, shell=True, stdout=lg, stderr=subprocess.STDOUT, executable="/bin/bash")))
            print(f"started fetch (log {lg.name})", flush=True)
            time.sleep(5)
        if "prep" in steps:
            procs.append(("prep", _spawn(cfg, "prep-frames", dargs, "prep")))
        if "queue" in steps:
            procs.append(("queue", _spawn(cfg, "queue", ["--depths", depth] if depth else [], "queue")))
        _wait(procs, cfg, depths)
    if "merge" in steps:
        for d in depths:
            if _merged(cfg, d):
                print(f"merge {d}: up to date ({cfg.out_parquet(d)})")
                continue
            _wait([(f"merge_{d}", _spawn(cfg, "merge", ["--depth", d], f"merge_{d}"))], cfg, depths)
    print("done.")


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="Run the whole pipeline of a field config (restartable).")
    ap.add_argument("--config", required=True)
    ap.add_argument("--steps", help="comma-separated subset of " + ",".join(ORDER) + " (default: all)")
    ap.add_argument("--depth", help="only this depth (frames, queue, merge)")
    ap.add_argument("--dry-run", action="store_true", help="print the plan and estimated volumes, do nothing")
    ap.add_argument("--yes", action="store_true", help="do not ask for confirmation before downloading")
    ap.add_argument("--chunked", action="store_true", help="chunked streaming mode (same as stream.enabled: true)")
    ap.add_argument("--list-patches", action="store_true", help="print the patch list (with phi1, phi2 for strips)")
    a = ap.parse_args(argv)
    run_field(load_config(a.config), a.steps.split(",") if a.steps else None, a.depth, a.dry_run, a.yes, a.chunked,
              a.list_patches)


def field_status(cfg, depths=None, write=True):
    """Per depth and role: done / gave up / failed (retry pending) / to do, fallbacks, CPU used; writes failed_tasks.csv."""
    import json
    from .queue import task_report
    from .run_patch import role_dir
    depths = list(depths or cfg.depths)
    pat = pd.read_csv(cfg.patches_csv)

    class _R:          # light runner: paths only (no frame tables)
        def __init__(self, d):
            self.w = cfg.depths[d].work_dir

        def pdir(self, n, b):
            return f"{self.w}/{role_dir(b)}/{n}"

        def attempts(self, n, b):
            p = f"{self.pdir(n, b)}/attempts.json"
            return json.load(open(p)) if os.path.exists(p) else []
    runners = {d: _R(d) for d in depths}
    tasks = [(d, n, b) for d in depths for n in pat.name for b in cfg.roles]
    rows = []
    for d in depths:
        for b in cfg.roles:
            st = dict(depth=d, band=b, done=0, gaveup=0, failed=0, todo=0, pass1=0, core_h=0.0)
            for n in pat.name:
                p = runners[d].pdir(n, b)
                if os.path.exists(f"{p}/DONE"):
                    st["done"] += 1
                    if os.path.exists(f"{p}/provenance.json"):
                        pv = json.load(open(f"{p}/provenance.json"))
                        st["core_h"] += float(pv.get("cpu_core_h") or 0) + float((pv.get("pass1") or {}).get("cpu_core_h") or 0)
                        st["pass1"] += int(b == "VISJ" and pv.get("pass") == 1 and bool(cfg.two_pass.get("enabled")))
                elif os.path.exists(f"{p}/GAVEUP"):
                    st["gaveup"] += 1
                elif os.path.exists(f"{p}/FAILED"):
                    st["failed"] += 1
                else:
                    st["todo"] += 1
            rows.append(st)
    tab = pd.DataFrame(rows).rename(columns={"pass1": "single_pass_fallbacks", "core_h": "cpu_core_h(provenance)"})
    print(tab.round(1).to_string(index=False))
    rep = task_report(cfg, runners, tasks)
    if write:
        path = os.path.join(cfg.work_dir, "failed_tasks.csv")
        os.makedirs(cfg.work_dir, exist_ok=True)
        rep.to_csv(path, index=False)
        print(f"{len(rep)} tasks failed at least once or used a fallback -> {path}")
    if len(rep):
        print(rep[["depth", "patch", "band", "state", "n_failed", "fallback", "last_error"]].to_string(index=False))
    return tab, rep


if __name__ == "__main__":
    main()
