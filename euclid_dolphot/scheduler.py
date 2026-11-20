"""Backends that run stage-B tasks (one task = (depth, patch, band) = one ``run-patch`` call).

``scheduler:`` in the config
  kind: local     subprocess pool on this machine: ``cores.jobs`` at a time x ``cores.threads`` OpenMP threads (default)
  kind: condor    HTCondor: the driver writes one submit description per batch (one ``queue`` item per task), runs the
                  submit command and then polls the patch directories for ``DONE`` / ``FAILED`` markers. The filesystem is
                  shared (no file transfer). Keys: ``submit_cmd`` (default ``condor_submit``), ``submit_template`` (default
                  ``"{cmd} {submit_file}"``: change it for a site wrapper), ``request_cpus`` (default cores.threads),
                  ``request_memory`` (default "32GB"), ``env_setup`` (shell line run before python, e.g. conda activate),
                  ``extra`` (dict of further submit-file commands, e.g. ``{"+JobFlavour": '"longlunch"'}``).
The wrapper script writes ``<patch dir>/FAILED`` when ``run-patch`` exits non-zero; the driver never kills condor jobs.
"""
from __future__ import annotations

import os
import shlex
import stat
import subprocess
import sys
import time


class LocalBackend:
    kind = "local"

    def __init__(self, cfg, runners, jobs, threads):
        self.cfg, self.runners, self.jobs, self.threads = cfg, runners, jobs, threads
        self.running = {}

    def capacity(self):
        return self.jobs - len(self.running)

    def start(self, task):
        d, n, b = task
        pd_ = self.runners[d].pdir(n, b)
        os.makedirs(pd_, exist_ok=True)
        self.running[task] = subprocess.Popen(
            [sys.executable, "-W", "ignore", "-m", "euclid_dolphot", "run-patch", "--config", self.cfg.path,
             n, "--depth", d, "--band", b, "--threads", str(self.threads)],
            stdout=open(f"{pd_}/run.log", "w"), stderr=subprocess.STDOUT)

    def flush(self):
        pass

    def reap(self):
        out = []
        for t, p in list(self.running.items()):
            if p.poll() is not None:
                del self.running[t]
                out.append((t, p.returncode))
        return out

    def outstanding(self):
        return len(self.running)


class CondorBackend:
    kind = "condor"

    def __init__(self, cfg, runners, threads, workdir=None):
        sc = cfg.scheduler
        self.cfg, self.runners = cfg, runners
        self.cmd = sc.get("submit_cmd", "condor_submit")
        self.template = sc.get("submit_template", "{cmd} {submit_file}")
        self.cpus = int(sc.get("request_cpus", threads))
        self.mem = sc.get("request_memory", "32GB")
        self.extra = sc.get("extra") or {}
        self.env_setup = sc.get("env_setup")
        self.dir = workdir or os.path.join(cfg.work_dir, "condor")
        os.makedirs(self.dir, exist_ok=True)
        self.pending, self.outst, self.nsub = [], set(), 0

    def capacity(self):
        return 10 ** 9

    def wrapper(self):
        path = os.path.join(self.dir, "run_patch.sh")
        lines = ["#!/bin/bash", "# usage: run_patch.sh PATCH DEPTH BAND PATCHDIR   (written by euclid_dolphot.scheduler)"]
        if self.env_setup:
            lines.append(self.env_setup)
        lines += [f"{shlex.quote(sys.executable)} -W ignore -m euclid_dolphot run-patch --config {shlex.quote(self.cfg.path)} "
                  f'"$1" --depth "$2" --band "$3" --threads {self.cpus}',
                  'rc=$?', 'if [ $rc -ne 0 ]; then echo "rc=$rc" > "$4/FAILED"; fi', 'exit $rc']
        open(path, "w").write("\n".join(lines) + "\n")
        os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR | stat.S_IXGRP)
        return path

    def start(self, task):
        d, n, b = task
        pd_ = self.runners[d].pdir(n, b)
        os.makedirs(pd_, exist_ok=True)
        if os.path.exists(f"{pd_}/FAILED"):
            os.remove(f"{pd_}/FAILED")
        self.pending.append(task)
        self.outst.add(task)

    def submit_text(self, tasks):
        lines = ["universe = vanilla", f"executable = {self.wrapper()}", "getenv = True",
                 f"request_cpus = {self.cpus}", f"request_memory = {self.mem}", "should_transfer_files = NO",
                 "notification = Never"]
        lines += [f"{k} = {v}" for k, v in self.extra.items()]
        for d, n, b in tasks:
            pd_ = self.runners[d].pdir(n, b)
            lines += [f"arguments = {n} {d} {b} {pd_}", f"initialdir = {pd_}", f"output = {pd_}/condor.out",
                      f"error = {pd_}/condor.err", f"log = {pd_}/condor.log", "queue 1", ""]
        return "\n".join(lines)

    def flush(self):
        if not self.pending:
            return None
        self.nsub += 1
        sf = os.path.join(self.dir, f"submit_{self.nsub:04d}.sub")
        open(sf, "w").write(self.submit_text(self.pending))
        cmd = self.template.format(cmd=self.cmd, submit_file=sf)
        r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
        open(os.path.join(self.dir, "submit.log"), "a").write(f"$ {cmd}\n{r.stdout}{r.stderr}")
        if r.returncode != 0:
            for t in self.pending:
                self.outst.discard(t)
            self.pending = []
            raise RuntimeError(f"submit failed (rc {r.returncode}): {cmd}\n{r.stderr}")
        self.pending = []
        return sf

    def reap(self):
        out = []
        for t in list(self.outst):
            if t in self.pending:
                continue
            pd_ = self.runners[t[0]].pdir(t[1], t[2])
            if os.path.exists(f"{pd_}/DONE"):
                out.append((t, 0))
            elif os.path.exists(f"{pd_}/FAILED"):
                out.append((t, 1))
            else:
                continue
            self.outst.discard(t)
        return out

    def outstanding(self):
        return len(self.outst)


def make_backend(cfg, runners, jobs, threads):
    kind = cfg.scheduler.get("kind", "local")
    if kind == "local":
        return LocalBackend(cfg, runners, jobs, threads)
    if kind == "condor":
        return CondorBackend(cfg, runners, threads)
    raise ValueError(f"scheduler.kind must be local|condor, got {kind!r}")
