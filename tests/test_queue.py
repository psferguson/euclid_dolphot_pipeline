"""queue.run_queue: retries with the retry ladder, GAVEUP for VISJ and its forced roles, failed_tasks.csv; the condor
backend with a fake submit command (formerly tests/test_scheduler.py)."""
import json
import os
import stat
import sys
from types import SimpleNamespace

import pandas as pd

from euclid_dolphot import queue as Q
from euclid_dolphot.queue import run_queue
from euclid_dolphot.scheduler import CondorBackend

LADDER = {"VISJ": [{"single_pass": True}, {"margin_arcmin": 0.6}], "H": [{"min_matched": 50}]}


class Runner:
    def __init__(self, work):
        self.work = work

    def pdir(self, n, b):
        return f"{self.work}/{'patches' if b == 'VISJ' else 'patches_' + b}/{n}"

    def runnable(self, n, b):       # forced roles only after VISJ is DONE, as in PatchRunner
        return b == "VISJ" or os.path.exists(f"{self.pdir(n, 'VISJ')}/DONE")

    def attempts(self, n, b):
        p = f"{self.pdir(n, b)}/attempts.json"
        return json.load(open(p)) if os.path.exists(p) else []

    def gave_up(self, n, b):
        return os.path.exists(f"{self.pdir(n, b)}/GAVEUP")

    def n_retries(self, b):
        return len(LADDER.get(b, LADDER["H"]))


def make_cfg(t, kind="local"):
    return SimpleNamespace(
        path=f"{t}/x.yaml", work_dir=f"{t}/work", chips_dir=f"{t}/work/chips", cores={"jobs": 2, "threads": 4},
        queue={}, depths={"d": SimpleNamespace(work_dir=f"{t}/work/d")}, roles=["VISJ", "H"], two_pass={},
        retry_steps=lambda b: LADDER.get(b, LADDER["H"]),
        scheduler={"kind": kind})


class ScriptedBackend:
    """Finishes each started task at once: outcome per task from ``script`` (list of rcs, consumed per attempt);
    a failure is recorded in attempts.json as run_patch does."""
    def __init__(self, runners, script):
        self.r, self.script, self.out, self.started = runners, script, [], []

    def capacity(self):
        return 10

    def start(self, t):
        self.started.append(t)
        d, n, b = t
        p = self.r[d].pdir(n, b)
        os.makedirs(p, exist_ok=True)
        rcs = self.script.get((n, b), [0])
        k = len(self.r[d].attempts(n, b))
        rc = rcs[min(k, len(rcs) - 1)]
        if rc == 0:
            open(f"{p}/DONE", "w").write("ok pass=2\n")
        else:
            json.dump(self.r[d].attempts(n, b) + [{"attempt": k, "error": f"dolphot rc={rc}"}], open(f"{p}/attempts.json", "w"))
            open(f"{p}/FAILED", "w").write("x")
        self.out.append((t, rc))

    def flush(self):
        pass

    def reap(self):
        o, self.out = self.out, []
        return o

    def outstanding(self):
        return len(self.out)


def run_scripted(tmp_path, monkeypatch, script, names=("a", "b")):
    r = Runner(f"{tmp_path}/work/d")
    be = ScriptedBackend({"d": r}, script)
    monkeypatch.setattr(Q, "make_backend", lambda *a: be)
    failed = run_queue(make_cfg(tmp_path), depths=["d"], names=list(names), runners={"d": r}, poll=0, check_stage_a=False,
                       log=lambda s: None)
    return r, be, failed


def test_retry_until_success(tmp_path, monkeypatch):
    r, be, failed = run_scripted(tmp_path, monkeypatch, {("a", "VISJ"): [-6, -6, 0]})
    assert failed == set() and os.path.exists(f"{r.pdir('a', 'VISJ')}/DONE")
    assert be.started.count(("d", "a", "VISJ")) == 3
    rep = pd.read_csv(f"{tmp_path}/work/failed_tasks.csv")
    assert list(rep.patch) == ["a"] and rep.state[0] == "done" and rep.n_failed[0] == 2


def test_gave_up_visj_blocks_forced(tmp_path, monkeypatch):
    r, be, failed = run_scripted(tmp_path, monkeypatch, {("a", "VISJ"): [-6]})
    assert be.started.count(("d", "a", "VISJ")) == 3            # 1 + 2 retry steps
    assert failed == {("d", "a", "VISJ"), ("d", "a", "H")}
    assert r.gave_up("a", "VISJ") and r.gave_up("a", "H") and "VISJ gave up" in open(f"{r.pdir('a', 'H')}/GAVEUP").read()
    assert os.path.exists(f"{r.pdir('b', 'H')}/DONE")
    rep = pd.read_csv(f"{tmp_path}/work/failed_tasks.csv")
    assert set(zip(rep.band, rep.state)) == {("VISJ", "gaveup"), ("H", "gaveup")}
    # restart: GAVEUP tasks are not retried ...
    r2, be2, _ = run_scripted(tmp_path, monkeypatch, {})
    assert be2.started == []


def test_retry_gaveup_flag(tmp_path, monkeypatch):
    r, _, _ = run_scripted(tmp_path, monkeypatch, {("a", "VISJ"): [-6]})
    be = ScriptedBackend({"d": r}, {})
    monkeypatch.setattr(Q, "make_backend", lambda *a: be)
    failed = run_queue(make_cfg(tmp_path), depths=["d"], names=["a", "b"], runners={"d": r}, poll=0, check_stage_a=False,
                       log=lambda s: None, retry_gaveup=True)
    assert failed == set() and os.path.exists(f"{r.pdir('a', 'H')}/DONE")


FAKE = """#!{python}
import subprocess, sys
for l in open(sys.argv[1]):
    if l.startswith("arguments"):
        n, d, b, pdir = l.split("=", 1)[1].split()
        mark = "FAILED" if n.endswith("bad") else "DONE"
        subprocess.Popen(["bash", "-c", f"sleep 0.2; echo x > {{pdir}}/{{mark}}"])
print("1 job(s) submitted to cluster 42.")
"""


def test_condor_backend_fake_submit(tmp_path):
    t = str(tmp_path)
    fake = f"{t}/fake_submit"
    open(fake, "w").write(FAKE.format(python=sys.executable))
    os.chmod(fake, os.stat(fake).st_mode | stat.S_IXUSR)
    cfg = make_cfg(t, "condor")
    cfg.scheduler = {"kind": "condor", "submit_cmd": fake, "submit_template": "{cmd} {submit_file}", "request_cpus": 8,
                     "request_memory": "16GB", "extra": {"+JobFlavour": '"longlunch"'}}
    r = Runner(f"{t}/work/d")
    failed = run_queue(cfg, depths=["d"], names=["p1", "p2", "p3bad"], runners={"d": r}, poll=0.2, check_stage_a=False,
                       log=lambda s: None)
    # p3bad VISJ fails on every attempt (1 + 2 retries) -> gave up, and its H with it
    assert failed == {("d", "p3bad", "VISJ"), ("d", "p3bad", "H")}, failed
    for n in ("p1", "p2"):
        assert os.path.exists(f"{r.pdir(n, 'VISJ')}/DONE") and os.path.exists(f"{r.pdir(n, 'H')}/DONE")
    assert not os.path.exists(f"{r.pdir('p3bad', 'H')}/DONE")
    sub = open(f"{t}/work/condor/submit_0001.sub").read()
    assert "request_cpus = 8" in sub and "+JobFlavour" in sub and sub.count("queue 1") == 3, sub
    assert "--threads 8" in open(f"{t}/work/condor/run_patch.sh").read()
    assert isinstance(CondorBackend, type)
