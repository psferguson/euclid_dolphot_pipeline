"""Run all patches (all depths, VIS+J then forced H), ``jobs`` at a time with ``threads`` OpenMP threads each.

Core budget = jobs x threads (plus stage A's nproc x SKY_THREADS if it runs at the same time). Tasks are
(depth, patch, band) in this order: depth by depth, patches nearest the field centre first, VISJ before H. A task
starts once every frame touching it has finished stage A (H also needs its VIS+J pass DONE). If the config sets
``queue.wait_for_stage_a: true`` nothing starts until stage A has prepared every frame (so stage A and the queue never
share the core budget).

Restartable: tasks with a DONE marker are skipped. Each task runs as a subprocess
(``python -m euclid_dolphot run-patch ...``) with its log in ``<patch dir>/run.log``.
Stop gracefully with ``touch <work_dir>/STOP`` of the first depth (running tasks finish, no new ones start).
"""
from __future__ import annotations

import glob
import os
import subprocess
import sys
import time

from .frames import load_frames
from .run_patch import PatchRunner


def run_queue(cfg, jobs=None, threads=None, depths=None, bands=("VISJ", "H")):
    jobs = jobs or int(cfg.cores["jobs"])
    threads = threads or int(cfg.cores["threads"])
    depths = list(depths or cfg.depths)
    runners = {d: PatchRunner(cfg, d) for d in depths}
    names = runners[depths[0]].patches.name.tolist()
    tasks = [(d, n, b) for d in depths for n in names for b in bands]
    stop_file = os.path.join(cfg.depths[depths[0]].work_dir, "STOP")
    log = lambda s: print(f"{time.strftime('%Y-%m-%d %H:%M:%S')} {s}", flush=True)
    done_path = lambda t: f"{runners[t[0]].pdir(t[1], t[2])}/DONE"

    if cfg.queue.get("wait_for_stage_a"):
        nframes = len(load_frames(cfg))
        while len(glob.glob(f"{cfg.chips_dir}/*.chips.json")) < nframes:
            time.sleep(60)
        log(f"stage A complete ({nframes} frames); {len(tasks)} tasks")

    running, failed = {}, set()
    while True:
        for t, p in list(running.items()):
            if p.poll() is not None:
                del running[t]
                if p.returncode == 0:
                    log(f"finished {t}: {open(done_path(t)).read().strip()}")
                else:
                    failed.add(t)
                    log(f"FAILED {t} (rc {p.returncode}); see {runners[t[0]].pdir(t[1], t[2])}/run.log")
        todo = [t for t in tasks if t not in running and t not in failed and not os.path.exists(done_path(t))]
        if not todo and not running:
            log(f"all tasks finished; {len(failed)} failed: {sorted(failed)}")
            break
        stop = os.path.exists(stop_file)
        if stop and not running:
            log("STOP file found; exiting")
            break
        if not stop:
            for t in todo:
                if len(running) >= jobs:
                    break
                d, n, b = t
                if runners[d].runnable(n, b):
                    pd_ = runners[d].pdir(n, b)
                    os.makedirs(pd_, exist_ok=True)
                    running[t] = subprocess.Popen(
                        [sys.executable, "-W", "ignore", "-m", "euclid_dolphot", "run-patch", "--config", cfg.path,
                         n, "--depth", d, "--band", b, "--threads", str(threads)],
                        stdout=open(f"{pd_}/run.log", "w"), stderr=subprocess.STDOUT)
                    log(f"started {t} ({len(running)} running, {len(todo) - 1} to go)")
        if not running and todo and not any(runners[t[0]].runnable(t[1], t[2]) for t in todo):
            if cfg.queue.get("wait_for_stage_a") or _stage_a_done(cfg):
                log(f"nothing runnable; {len(todo)} tasks blocked (failed VIS+J?): {todo[:4]}")
                break
        time.sleep(30)


def _stage_a_done(cfg):
    return len(glob.glob(f"{cfg.chips_dir}/*.chips.json")) >= len(load_frames(cfg))
