"""Run all patches (all depths, VIS+J then forced H) through the configured scheduler (``scheduler.kind``: local or condor).

Local: ``jobs`` at a time with ``threads`` OpenMP threads each; core budget = jobs x threads (plus stage A's
nproc x SKY_THREADS if it runs at the same time). Condor: see scheduler.py. Tasks are (depth, patch, band) in this order:
depth by depth, patches nearest the field centre first, VISJ before H. A task starts once every frame touching it has
finished stage A and its reference mosaic is downloaded (H also needs its VIS+J pass DONE). If the config sets
``queue.wait_for_stage_a: true`` nothing starts until stage A has prepared every frame (so stage A and the queue never
share the core budget).

Restartable: tasks with a DONE marker are skipped. Each local task runs as a subprocess
(``python -m euclid_dolphot run-patch ...``) with its log in ``<patch dir>/run.log``.
Stop gracefully with ``touch <work_dir>/STOP`` of the first depth (running tasks finish, no new ones start).
``names`` restricts the queue to some patches (used by the chunked streaming mode).
"""
from __future__ import annotations

import glob
import os
import time

from .frames import load_frames
from .run_patch import PatchRunner
from .scheduler import make_backend


def run_queue(cfg, jobs=None, threads=None, depths=None, bands=("VISJ", "H"), names=None, runners=None, poll=30,
              check_stage_a=True, log=None):
    jobs = jobs or int(cfg.cores["jobs"])
    threads = threads or int(cfg.cores["threads"])
    depths = list(depths or cfg.depths)
    runners = runners or {d: PatchRunner(cfg, d) for d in depths}
    names = list(names) if names is not None else runners[depths[0]].patches.name.tolist()
    tasks = [(d, n, b) for d in depths for n in names for b in bands]
    stop_file = os.path.join(cfg.depths[depths[0]].work_dir, "STOP")
    log = log or (lambda s: print(f"{time.strftime('%Y-%m-%d %H:%M:%S')} {s}", flush=True))
    done_path = lambda t: f"{runners[t[0]].pdir(t[1], t[2])}/DONE"
    be = make_backend(cfg, runners, jobs, threads)

    if check_stage_a and cfg.queue.get("wait_for_stage_a"):
        nframes = len(load_frames(cfg, depths))
        while len(glob.glob(f"{cfg.chips_dir}/*.chips.json")) < nframes:
            time.sleep(60)
        log(f"stage A complete ({nframes} frames); {len(tasks)} tasks")

    failed, started = set(), set()
    while True:
        for t, rc in be.reap():
            if rc == 0:
                log(f"finished {t}: {open(done_path(t)).read().strip()}")
            else:
                failed.add(t)
                log(f"FAILED {t} (rc {rc}); see {runners[t[0]].pdir(t[1], t[2])}/run.log or condor.err")
        todo = [t for t in tasks if t not in started and t not in failed and not os.path.exists(done_path(t))]
        waiting = [t for t in todo]
        if not todo and not be.outstanding():
            log(f"all tasks finished; {len(failed)} failed: {sorted(failed)}")
            break
        stop = os.path.exists(stop_file)
        if stop and not be.outstanding():
            log("STOP file found; exiting")
            break
        if not stop:
            n0 = 0
            for t in todo:
                if be.capacity() <= 0:
                    break
                d, n, b = t
                if runners[d].runnable(n, b):
                    be.start(t)
                    started.add(t)
                    n0 += 1
                    log(f"started {t} ({be.outstanding()} running, {len(todo) - n0} to go)")
            be.flush()
        # tasks the backend finished are no longer 'started' (a rerun of a failed task needs a restart of the queue)
        if not be.outstanding() and todo and not any(runners[t[0]].runnable(t[1], t[2]) for t in todo if t not in started):
            if cfg.queue.get("wait_for_stage_a") or not check_stage_a or _stage_a_done(cfg, depths):
                log(f"nothing runnable; {len(todo)} tasks blocked (failed VIS+J? frames missing?): {todo[:4]}")
                break
        time.sleep(poll)
    return failed


def _stage_a_done(cfg, depths=None):
    return len(glob.glob(f"{cfg.chips_dir}/*.chips.json")) >= len(load_frames(cfg, depths))
