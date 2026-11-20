"""Scheduler tests that need no data: the condor backend with a fake submit command that 'runs' the jobs in the
background (writes DONE, or FAILED for patches named *bad*). Run: python tests/test_scheduler.py"""
import os
import stat
import sys
import tempfile
from types import SimpleNamespace

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from euclid_dolphot.queue import run_queue          # noqa: E402
from euclid_dolphot.scheduler import CondorBackend   # noqa: E402

FAKE = """#!/usr/bin/env python3
import subprocess, sys
for l in open(sys.argv[1]):
    if l.startswith("arguments"):
        n, d, b, pdir = l.split("=", 1)[1].split()
        mark = "FAILED" if n.endswith("bad") else "DONE"
        subprocess.Popen(["bash", "-c", f"sleep 1; echo x > {pdir}/{mark}"])
print("1 job(s) submitted to cluster 42.")
"""


class Runner:
    def __init__(self, work):
        self.work = work

    def pdir(self, n, b):
        return f"{self.work}/{'patches' if b == 'VISJ' else 'patches_H'}/{n}"

    def runnable(self, n, b):       # H only after VISJ is DONE, as in PatchRunner
        return b == "VISJ" or os.path.exists(f"{self.pdir(n, 'VISJ')}/DONE")


def main():
    with tempfile.TemporaryDirectory() as t:
        fake = f"{t}/fake_submit"
        open(fake, "w").write(FAKE)
        os.chmod(fake, os.stat(fake).st_mode | stat.S_IXUSR)
        cfg = SimpleNamespace(
            path=f"{t}/x.yaml", work_dir=f"{t}/work", chips_dir=f"{t}/work/chips", cores={"jobs": 1, "threads": 4},
            queue={}, depths={"d": SimpleNamespace(work_dir=f"{t}/work/d")},
            scheduler={"kind": "condor", "submit_cmd": fake, "submit_template": "{cmd} {submit_file}", "request_cpus": 8,
                       "request_memory": "16GB", "extra": {"+JobFlavour": '"longlunch"'}})
        r = Runner(f"{t}/work/d")
        names = ["p1", "p2", "p3bad"]
        failed = run_queue(cfg, depths=["d"], names=names, runners={"d": r}, poll=0.5, check_stage_a=False)
        assert failed == {("d", "p3bad", "VISJ")}, failed
        for n in ("p1", "p2"):
            assert os.path.exists(f"{r.pdir(n, 'VISJ')}/DONE") and os.path.exists(f"{r.pdir(n, 'H')}/DONE")
        assert not os.path.exists(f"{r.pdir('p3bad', 'H')}/DONE")      # H never started after a failed VIS+J
        sub = open(f"{t}/work/condor/submit_0001.sub").read()
        assert "request_cpus = 8" in sub and "+JobFlavour" in sub and sub.count("queue 1") == 3, sub
        assert "--threads 8" in open(f"{t}/work/condor/run_patch.sh").read()
        print(sub)
        print("OK")


if __name__ == "__main__":
    main()
