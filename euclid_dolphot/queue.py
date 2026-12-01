"""Run all patches (all depths, VISJ then the forced roles) through the configured scheduler (``scheduler.kind``: local
or condor).

Local: ``jobs`` at a time with ``threads`` OpenMP threads each; core budget = jobs x threads (plus stage A's
nproc x SKY_THREADS if it runs at the same time). Condor: see scheduler.py. Tasks are (depth, patch, role) in this order:
depth by depth, patches nearest the field centre first, VISJ before the forced roles (H, ...). A task starts once every
frame touching it has finished stage A and its reference mosaic is downloaded (a forced role also needs its VISJ DONE).
If the config sets ``queue.wait_for_stage_a: true`` nothing starts until stage A has prepared every frame.

Retries: a failed task is started again at once with the next step of its retry ladder (``retry:`` in the config,
config.DEFAULT_RETRY; run_patch applies the step, attempts.json keeps the history) until the ladder is used up; then the
task gets a GAVEUP marker, and so do the forced roles of a VISJ task that gave up. ``<log dir>/failed_tasks.csv`` lists
every task that failed at least once (attempts, final state, last error, fallbacks) and is rewritten whenever that
changes; ``edv status`` prints the same. A restart retries GAVEUP tasks only with ``--retry-gaveup`` (``run_queue(...,
retry_gaveup=True)``), which clears their history.

Restartable: tasks with a DONE marker are skipped. Each local task runs as a subprocess
(``python -m euclid_dolphot run-patch ...``) with its log in ``<patch dir>/run.log``.
Stop gracefully with ``touch <work_dir>/STOP`` of the first depth (running tasks finish, no new ones start).
``names`` restricts the queue to some patches (used by the chunked streaming mode).
"""
from __future__ import annotations

import glob
import json
import os
import time

import pandas as pd

from .frames import load_frames
from .run_patch import PatchRunner
from .scheduler import make_backend


def task_report(cfg, runners, tasks):
    """DataFrame of tasks that failed at least once or used a fallback: depth, patch, band, attempts, state, error."""
    rows = []
    for d, n, b in tasks:
        R = runners[d]
        pd_ = R.pdir(n, b)
        hist = R.attempts(n, b)
        prov = {}
        if os.path.exists(f"{pd_}/provenance.json"):
            prov = json.load(open(f"{pd_}/provenance.json"))
        if not hist and not prov.get("fallback") and not os.path.exists(f"{pd_}/GAVEUP"):
            continue
        state = ("done" if os.path.exists(f"{pd_}/DONE") else "gaveup" if os.path.exists(f"{pd_}/GAVEUP")
                 else "failed" if os.path.exists(f"{pd_}/FAILED") else "pending")
        last = hist[-1] if hist else {}
        rows.append(dict(depth=d, patch=n, band=b, state=state, n_failed=len(hist), pass_=prov.get("pass"),
                         fallback=prov.get("fallback", ""), last_step=json.dumps(last.get("step", {})),
                         last_error=(last.get("error") or "").splitlines()[0][:200] if last else "",
                         gaveup_reason=open(f"{pd_}/GAVEUP").read().strip() if state == "gaveup" else ""))
    return pd.DataFrame(rows, columns=["depth", "patch", "band", "state", "n_failed", "pass_", "fallback", "last_step",
                                       "last_error", "gaveup_reason"]).rename(columns={"pass_": "pass"})


def write_report(cfg, runners, tasks, path=None):
    path = path or os.path.join(cfg.work_dir, "failed_tasks.csv")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    rep = task_report(cfg, runners, tasks)
    rep.to_csv(path + ".tmp", index=False)
    os.replace(path + ".tmp", path)
    return rep


def give_up(R, n, b, reason):
    d = R.pdir(n, b)
    os.makedirs(d, exist_ok=True)
    open(f"{d}/GAVEUP", "w").write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} {reason}\n")


def run_queue(cfg, jobs=None, threads=None, depths=None, bands=None, names=None, runners=None, poll=30,
              check_stage_a=True, log=None, retry_gaveup=False):
    jobs = jobs or int(cfg.cores["jobs"])
    threads = threads or int(cfg.cores["threads"])
    bands = tuple(bands or cfg.roles)
    depths = list(depths or cfg.depths)
    runners = runners or {d: PatchRunner(cfg, d) for d in depths}
    names = list(names) if names is not None else runners[depths[0]].patches.name.tolist()
    tasks = [(d, n, b) for d in depths for n in names for b in bands]
    stop_file = os.path.join(cfg.depths[depths[0]].work_dir, "STOP")
    log = log or (lambda s: print(f"{time.strftime('%Y-%m-%d %H:%M:%S')} {s}", flush=True))
    done_path = lambda t: f"{runners[t[0]].pdir(t[1], t[2])}/DONE"
    gaveup = lambda t: runners[t[0]].gave_up(t[1], t[2])
    be = make_backend(cfg, runners, jobs, threads)

    if retry_gaveup:
        for t in tasks:
            if gaveup(t):
                pd_ = runners[t[0]].pdir(t[1], t[2])
                for f in ("GAVEUP", "FAILED", "attempts.json"):
                    if os.path.exists(f"{pd_}/{f}"):
                        os.rename(f"{pd_}/{f}", f"{pd_}/{f}.{time.strftime('%Y%m%d%H%M%S')}")
                log(f"cleared GAVEUP of {t}")

    if check_stage_a and cfg.queue.get("wait_for_stage_a"):
        nframes = len(load_frames(cfg, depths))
        while len(glob.glob(f"{cfg.chips_dir}/*.chips.json")) < nframes:
            time.sleep(60)
        log(f"stage A complete ({nframes} frames); {len(tasks)} tasks")

    failed, started, nfails = set(), set(), {}

    def handle_failure(t, rc):
        d, n, b = t
        R = runners[d]
        nfails[t] = nfails.get(t, 0) + 1          # also counts failures that never reached attempts.json
        nfail = max(len(R.attempts(n, b)), nfails[t])
        if nfail <= R.n_retries(b):
            nxt = cfg.retry_steps(b)[nfail - 1]
            log(f"FAILED {t} (rc {rc}, attempt {nfail - 1}); retrying with step {nxt}")
            started.discard(t)
            return
        failed.add(t)
        give_up(R, n, b, f"{nfail} failed attempts (rc {rc})")
        log(f"GAVE UP {t} after {nfail} attempts; see {R.pdir(n, b)}/attempts.json")
        if b == "VISJ":
            for b2 in bands:
                if b2 != "VISJ" and not os.path.exists(done_path((d, n, b2))):
                    give_up(R, n, b2, "VISJ gave up")
                    failed.add((d, n, b2))
        write_report(cfg, runners, tasks)

    while True:
        for t, rc in be.reap():
            if rc == 0:
                log(f"finished {t}: {open(done_path(t)).read().strip()}")
                if "fallback=" in open(done_path(t)).read():
                    write_report(cfg, runners, tasks)
            else:
                handle_failure(t, rc)
        todo = [t for t in tasks if t not in started and t not in failed and not os.path.exists(done_path(t))
                and not gaveup(t)]
        if not todo and not be.outstanding():
            ng = [t for t in tasks if gaveup(t)]
            write_report(cfg, runners, tasks)
            log(f"all tasks finished; {len(ng)} gave up: {sorted(ng)[:10]}{' ...' if len(ng) > 10 else ''} "
                f"(report: {cfg.work_dir}/failed_tasks.csv)")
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
        if not be.outstanding() and todo and not any(runners[t[0]].runnable(t[1], t[2]) for t in todo if t not in started):
            if cfg.queue.get("wait_for_stage_a") or not check_stage_a or _stage_a_done(cfg, depths):
                write_report(cfg, runners, tasks)
                log(f"nothing runnable; {len(todo)} tasks blocked (frames missing?): {todo[:4]}")
                break
        time.sleep(poll)
    return failed


def _stage_a_done(cfg, depths=None):
    return len(glob.glob(f"{cfg.chips_dir}/*.chips.json")) >= len(load_frames(cfg, depths))
