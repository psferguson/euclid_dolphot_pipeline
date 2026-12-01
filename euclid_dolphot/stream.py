"""Chunked streaming mode: process a large field piece by piece so that only a fraction of the data is on disk.

Patches are grouped into chunks (default: the up-to-16 patches of one MER tile; tiles are visited by a nearest-neighbour
walk from the field centre so consecutive chunks share frames). For each chunk:

  1. stage in:  fetch the frames its patches need (union of ``frames_needed`` over the chunk's patches, depths and bands)
                that are not on disk, stage A (mask/split/calcsky) them into the chip pool, fetch the chunk's MER mosaics;
  2. run:       the chunk's patches (VISJ then H, all depths) through the scheduler (local or condor);
  3. clean up:  a frame's raw file, chips (+ .sky.fits), ``.chips.json`` marker are deleted once EVERY task (depth, patch,
                band; in any chunk) that needs the frame has a DONE marker; a tiny ``<frame>.gc`` marker replaces the
                ``.chips.json``. A frame that a later chunk needs again is downloaded and prepped again (logged).

``stream_ledger.csv`` in the work dir records, per frame: gb (estimate), n_patches_needing (tasks: depth x patch x band),
n_done, state (pending|fetched|prepped|deleted), n_downloads. The disk state is the truth (the ledger is rebuilt from
it), so the driver can be killed and restarted at any time.

Config (``stream:``): enabled, chunk (``tile`` or a number of patches), max_raw_gb (disk budget for raw + chip files, using
7.3 GB per VIS and 0.8 GB per NISP frame for each of raw and chips; None = no limit), lookahead (chunks staged ahead
while the current one runs; 0 = sequential), delete_raw_after_prep (default true: the raw file is not needed after stage A,
halves the disk use; set false to keep raw until the frame's last task is done), delete_mosaics (default false: after a
patch's VIS+J run the ring/core stamps of the merge are saved in ``<name>.ring.npz`` and a tile's mosaic is deleted once all
its patches have them; the merge then needs no mosaic).

Bounded disk with failures: a task that GAVE UP (retries used up, queue.py) counts as finished for the clean-up
(``gc_gaveup``, default true), so one crashing patch does not pin its frames for the rest of the run; ``edv restage`` +
``edv queue --retry-gaveup`` bring it back. Frames needed by the artificial-star patches (``ast.enabled`` with
``ast.keep_frames``, ast.py) are never deleted, so ASTs need no restage.

Kept after clean-up: .phot, .info, .apcor, .psfs, .columns, .psf.fits (keep_psf), ref_vis*, dolphot.param, logs, DONE. The
chip symlinks in the patch directories dangle; the merge does not read them. Artificial-star tests (FakeStars) need the
chips again: ``edv-restage`` fetches and preps exactly the frames of chosen patches.
"""
from __future__ import annotations

import os
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

from . import frames as F
from .queue import run_queue
from .run_patch import PatchRunner

GB_VIS, GB_NISP = 7.3, 0.8


def frame_gb(fname):
    return GB_VIS if "_VIS_" in fname or fname.startswith("EUC_VIS") else GB_NISP


def make_chunks(patches: pd.DataFrame, chunk="tile"):
    """List of lists of patch names. Tiles in a nearest-neighbour walk from the tile closest to the first (innermost) patch
    (patches.csv is sorted by distance from the field centre); patches in a tile in a serpentine order."""
    tiles = patches.drop_duplicates("tile")[["tile", "tile_ra", "tile_dec"]].reset_index(drop=True)
    cx = np.cos(np.radians(tiles.tile_dec.values))
    order, left = [0], set(range(1, len(tiles)))
    while left:
        i = order[-1]
        d = {j: np.hypot((tiles.tile_ra[j] - tiles.tile_ra[i]) * cx[i], tiles.tile_dec[j] - tiles.tile_dec[i]) for j in left}
        j = min(d, key=d.get)
        order.append(j)
        left.remove(j)
    names = []
    for t in tiles.tile[order]:
        p = patches[patches.tile == t].copy()
        p["_o"] = [(a, b if a % 2 == 0 else -b) for a, b in zip(p.ix, p.iy)]
        names.append(p.sort_values("_o").name.tolist())
    if chunk == "tile" or chunk is None:
        return names
    flat = [n for g in names for n in g]
    k = int(chunk)
    return [flat[i:i + k] for i in range(0, len(flat), k)]


class Streamer:
    def __init__(self, cfg, depths=None, bands=None, log=None, runners=None):
        self.cfg, self.bands = cfg, tuple(bands or cfg.roles)
        self.depths = list(depths or cfg.depths)
        self.sc = {"chunk": "tile", "max_raw_gb": None, "lookahead": 1, "delete_mosaics": False,
                   "delete_raw_after_prep": True, "gc_gaveup": True, **cfg.stream}
        self.log = log or (lambda s: print(f"{time.strftime('%Y-%m-%d %H:%M:%S')} {s}", flush=True))
        self.runners = runners or {d: PatchRunner(cfg, d) for d in self.depths}
        self.patches = self.runners[self.depths[0]].patches
        self.fr = F.load_frames(cfg, self.depths).drop_duplicates("file_name").set_index("file_name", drop=False)
        self.chunks = make_chunks(self.patches, self.sc["chunk"])
        self.ledger_path = os.path.join(cfg.work_dir, "stream_ledger.csv")
        self.cond = threading.Condition()
        self._ledger_lock = threading.Lock()
        self.chunk_running = False
        self._build_needs()
        self.keep = set()
        if cfg.ast.get("enabled") and cfg.ast.get("keep_frames", True):
            from .ast import ast_patches
            for n in ast_patches(cfg, self.patches):
                for d in self.depths:
                    for b in self.bands:
                        self.keep |= set(self.runners[d].frames_needed(n, b))
        self.ndl = {}

    # -- bookkeeping -------------------------------------------------------------------------------------------
    def _build_needs(self):
        self.need = {}                       # frame -> set of tasks (depth, patch, band)
        self.chunk_frames = []
        for ch in self.chunks:
            fs = set()
            for d in self.depths:
                for n in ch:
                    for b in self.bands:
                        for f in self.runners[d].frames_needed(n, b):
                            fs.add(f)
                            self.need.setdefault(f, set()).add((d, n, b))
            self.chunk_frames.append(fs)

    def _marker(self, f):
        return f"{self.cfg.chips_dir}/{f.replace('.fits', '.chips.json')}"

    def _gcm(self, f):
        return f"{self.cfg.chips_dir}/{f.replace('.fits', '.gc')}"

    def _raw(self, f):
        return f"{self.fr.raw_dir[f]}/{f}"

    def state(self, f):
        if os.path.exists(self._marker(f)):
            return "prepped"
        if os.path.exists(self._gcm(f)):
            return "deleted"
        if os.path.exists(self._raw(f)) and not os.path.exists(self._raw(f) + ".part"):
            return "fetched"
        return "pending"

    def n_done(self, f):
        """Tasks needing frame f that are finished (DONE, or GAVEUP when stream.gc_gaveup)."""
        g = self.sc.get("gc_gaveup", True)
        return sum(os.path.exists(f"{self.runners[d].pdir(n, b)}/DONE")
                   or (g and os.path.exists(f"{self.runners[d].pdir(n, b)}/GAVEUP")) for d, n, b in self.need[f])

    def in_use_gb(self):
        tot = 0.0
        for f in self.need:
            s = self.state(f)
            raw = os.path.exists(self._raw(f))
            tot += frame_gb(f) * ((1 if raw else 0) + (1 if s == "prepped" else 0))
        return tot

    def write_ledger(self):
        rows = [dict(frame=f, gb=frame_gb(f), n_patches_needing=len(self.need[f]), n_done=self.n_done(f),
                     state=self.state(f), n_downloads=self.ndl.get(f, 0)) for f in sorted(self.need)]
        with self._ledger_lock:
            os.makedirs(os.path.dirname(self.ledger_path), exist_ok=True)
            pd.DataFrame(rows).to_csv(self.ledger_path + ".tmp", index=False)
            os.replace(self.ledger_path + ".tmp", self.ledger_path)

    # -- stage in ----------------------------------------------------------------------------------------------
    def _steady_gb(self, frames):
        keep_raw = not self.sc["delete_raw_after_prep"]
        return sum(frame_gb(f) * (2 if keep_raw else 1) for f in frames)

    def stage_in(self, k):
        cfg = self.cfg
        # restart: skip frames whose every patch already has its DONE marker (gc deleted their raw/chips after the
        # first run; re-fetching and re-prepping them would only feed a queue with nothing left to run)
        todo = sorted(f for f in self.chunk_frames[k]
                      if self.state(f) != "prepped" and self.n_done(f) < len(self.need[f]))
        cap = self.sc["max_raw_gb"]
        if cap and todo:
            need = self._steady_gb(todo)
            with self.cond:
                while self.chunk_running and self.in_use_gb() + need > cap:
                    self.cond.wait(30)
                if self.in_use_gb() + need > cap:
                    self.log(f"chunk {k}: needs {need:.0f} GB, {self.in_use_gb():.0f} GB in use > max_raw_gb {cap}: "
                             f"proceeding anyway (nothing else can be freed)")
        redo = [f for f in todo if self.state(f) == "deleted"]
        if redo:
            self.log(f"chunk {k}: re-downloading {len(redo)} frames that were already deleted (needed again): {redo[:2]}...")
        for f in redo:
            os.remove(self._gcm(f))
        fetch_list = [f for f in todo if not os.path.exists(self._raw(f))]
        for f in fetch_list:
            self.ndl[f] = self.ndl.get(f, 0) + 1
        self.log(f"chunk {k}/{len(self.chunks)}: {len(self.chunks[k])} patches, {len(self.chunk_frames[k])} frames, "
                 f"{len(fetch_list)} to download ({sum(frame_gb(f) for f in fetch_list):.0f} GB), {len(todo)} to prep")
        self._fetch_mosaics(k)
        for rd, g in self.fr.loc[fetch_list].groupby("raw_dir"):
            keys = [r.key if "key" in g else F.frame_key(r.file_path, r.file_name) for r in g.itertuples()]
            ok = F.fetch(keys, rd, 6, None) if keys else True
            if not ok:
                raise RuntimeError(f"chunk {k}: download failed, see output")
        self.write_ledger()
        self._prep(todo)
        self.write_ledger()

    def _fetch_mosaics(self, k):
        m = self.patches[self.patches.name.isin(self.chunks[k])].drop_duplicates("mosaic")
        miss = m[[not os.path.exists(f"{self.cfg.mosaic_dir}/{f}") for f in m.mosaic]]
        if len(miss):
            F.fetch([r.mosaic_key if "mosaic_key" in miss else F.mosaic_key(r.tile, r.mosaic) for r in miss.itertuples()],
                    self.cfg.mosaic_dir, 4)

    def _prep(self, frames):
        if not frames:
            return
        lst = os.path.join(self.cfg.work_dir, "stream_prep_list.txt")
        open(lst, "w").write("\n".join(frames) + "\n")
        os.makedirs(self.cfg.work_dir, exist_ok=True)
        with open(os.path.join(self.cfg.work_dir, "prep.log"), "a") as lg:
            rc = subprocess.run([sys.executable, "-W", "ignore", "-m", "euclid_dolphot", "prep-frames", "--config",
                                 self.cfg.path, "--frames-list", lst, "--once"], stdout=lg, stderr=subprocess.STDOUT).returncode
        miss = [f for f in frames if not os.path.exists(self._marker(f))]
        if rc != 0 or miss:
            raise RuntimeError(f"stage A failed for {len(miss)} frames (rc {rc}); see {self.cfg.work_dir}/prep.log")
        if self.sc["delete_raw_after_prep"]:
            for f in frames:
                if os.path.exists(self._raw(f)):
                    os.remove(self._raw(f))

    # -- clean up ----------------------------------------------------------------------------------------------
    def gc(self):
        import glob
        nfr, gb = 0, 0.0
        for f in self.need:
            if self.state(f) not in ("prepped", "fetched") or self.n_done(f) < len(self.need[f]) or f in self.keep:
                continue
            stem = f"{self.cfg.chips_dir}/{f[:-5]}"
            for p in glob.glob(stem + ".chip*.fits") + [stem + ".chips.json", stem + ".dropped.json", self._raw(f)]:
                if os.path.exists(p):
                    os.remove(p)
            open(self._gcm(f), "w").write(time.strftime("%Y-%m-%d %H:%M:%S") + "\n")
            nfr += 1
            gb += frame_gb(f)
        self.log(f"clean-up: {nfr} frames deleted (~{gb:.0f} GB of raw per copy)")
        if self.sc["delete_mosaics"]:
            self._gc_mosaics()

    def _ring_all(self, names):
        from .merge import precompute_ring
        for d in self.depths:
            for n in names:
                pdir = self.runners[d].pdir(n, "VISJ")
                if os.path.exists(f"{pdir}/DONE") and not os.path.exists(f"{pdir}/{n}.ring.npz"):
                    precompute_ring(self.cfg, self.cfg.depths[d], n)

    def _gc_mosaics(self):
        for mos, g in self.patches.groupby("mosaic"):
            p = f"{self.cfg.mosaic_dir}/{mos}"
            if os.path.exists(p) and all(os.path.exists(f"{self.runners[d].pdir(n, 'VISJ')}/{n}.ring.npz")
                                         for d in self.depths for n in g.name):
                os.remove(p)
                self.log(f"deleted mosaic {mos}")

    # -- main loop ---------------------------------------------------------------------------------------------
    def run(self, poll=30):
        n = len(self.chunks)
        self.log(f"streaming {n} chunks, {sum(map(len, self.chunks))} patches, {len(self.need)} frames; "
                 f"max_raw_gb={self.sc['max_raw_gb']} lookahead={self.sc['lookahead']}")
        pool = ThreadPoolExecutor(1)
        futs = {}
        failed = set()
        for k in range(n):
            for j in range(k, min(n, k + 1 + int(self.sc["lookahead"]))):
                if j not in futs:
                    futs[j] = pool.submit(self.stage_in, j)
            futs[k].result()
            with self.cond:
                self.chunk_running = True
            try:
                failed |= run_queue(self.cfg, depths=self.depths, bands=self.bands, names=self.chunks[k],
                                    runners=self.runners, poll=poll, check_stage_a=False, log=self.log)
                if self.sc["delete_mosaics"]:
                    self._ring_all(self.chunks[k])
            finally:
                with self.cond:
                    self.chunk_running = False
                    self.gc()
                    self.write_ledger()
                    self.cond.notify_all()
        pool.shutdown()
        self.log(f"streaming finished; {len(failed)} failed tasks: {sorted(failed)[:10]}")
        return failed


def restage(cfg, depth, names, bands=None, log=print):
    """Fetch and prep exactly the frames needed by the named patches (e.g. before artificial-star tests); nothing is
    deleted afterwards. Mosaics are not needed (the patch directories keep ref_vis*)."""
    s = Streamer(cfg, [depth], bands, log=log)
    fs = set()
    for n in names:
        for b in s.bands:
            fs |= set(s.runners[depth].frames_needed(n, b))
    s.chunk_frames = [fs]
    s.chunks = [list(names)]
    s.sc["max_raw_gb"] = None
    s.sc["delete_raw_after_prep"] = False
    s._fetch_mosaics = lambda k: None
    s.stage_in(0)
    log(f"restaged {len(fs)} frames for {len(names)} patches")
