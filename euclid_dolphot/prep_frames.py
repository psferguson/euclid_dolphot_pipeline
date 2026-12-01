"""Stage A: mask + split + calcsky every downloaded frame ONCE into a shared chip pool.

For each raw frame that is complete (no ``.part``) and not yet done:
  copy -> vismask/nispmask -> splitgroups -> drop empty chips and chips whose centre is farther than ``rmax_deg`` from
  the field centre (strip/polygon regions: also chips whose centre is farther than ``region.chip_pad_deg``, default 0.25,
  outside the region: patch cores reach 0.09 deg beyond it, plus the 0.4' margin and a NISP detector half-diagonal of
  0.12 deg) -> calcsky on the rest (threaded, one retry, a chip that fails twice is dropped and listed in
  ``<frame>.dropped.json``) -> write ``<frame>.chips.json`` (chip name, size, corner RA/Dec) as the done marker.

A frame without marker is redone from a fresh copy (an interrupted run may have dropped chips), so never delete raw
frames before stage A has finished. Loops until every frame is processed (and, if the frame set has a fetch log, until
the log says ALLDONE), so it can run while the download is still going. Cores used = nproc x SKY_THREADS.
"""
from __future__ import annotations

import glob
import json
import os
import shutil
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

from . import tools
from .frames import load_frames


def _rm_chip(c):
    os.remove(c)
    if os.path.exists(c[:-5] + ".sky.fits"):
        os.remove(c[:-5] + ".sky.fits")


def prep_frame(args):
    cfg, fname, raw_dir, sky_threads = args
    tools.set_bin_dir(cfg.bin_dir)
    C0 = cfg.centre
    reg = None
    if cfg.region.get("kind") in ("strip", "polygon"):
        from .region import make_region
        reg = make_region(cfg)
        pad = float(cfg.region.get("chip_pad_deg", 0.25))
    src = f"{raw_dir}/{fname}"
    dst = f"{cfg.chips_dir}/{fname}"
    marker = dst.replace(".fits", ".chips.json")
    if os.path.exists(marker):
        return fname, None
    t0 = time.time()
    for c in glob.glob(dst.replace(".fits", ".chip*.fits")):   # no marker -> redo from a fresh copy
        os.remove(c)
    shutil.copy(src, dst)
    tools.mask_and_split(dst)                                  # removes dst after splitting
    chips = sorted(c for c in glob.glob(dst.replace(".fits", ".chip*.fits")) if not c.endswith(".sky.fits"))
    keep = []
    for c in chips:
        h = fits.getheader(c)
        if h.get("NAXIS", 0) == 0:
            os.remove(c)
            continue
        w = WCS(h)
        nx, ny = h["NAXIS1"], h["NAXIS2"]
        ra, dec = w.pixel_to_world_values([0, nx - 1, nx - 1, 0, nx / 2], [0, 0, ny - 1, ny - 1, ny / 2])
        if SkyCoord(ra[4], dec[4], unit="deg").separation(C0).deg > cfg.rmax_deg or \
                (reg is not None and not bool(reg.contains(ra[4], dec[4], pad))):
            _rm_chip(c)
            continue
        keep.append((c, nx, ny, ra, dec))

    def sky(c):                                   # calcsky occasionally fails; retry once, else drop the chip
        err = None
        for _ in range(2):
            try:
                tools.calcsky(c)
                return None
            except RuntimeError as e:
                err = str(e).splitlines()[0]
        return err

    with ThreadPoolExecutor(sky_threads) as ex:
        errs = list(ex.map(sky, [k[0] for k in keep]))
    out, bad = [], []
    for (c, nx, ny, ra, dec), err in zip(keep, errs):
        if err:
            bad.append(os.path.basename(c))
            _rm_chip(c)
            print(f"WARNING calcsky failed twice, chip dropped: {os.path.basename(c)} ({err})", flush=True)
            continue
        out.append(dict(chip=os.path.basename(c)[:-5], nx=nx, ny=ny, ra=list(map(float, ra[:4])),
                        dec=list(map(float, dec[:4]))))
    json.dump(out, open(marker, "w"))
    if bad:
        json.dump(bad, open(marker.replace(".chips.json", ".dropped.json"), "w"))
    return fname, (len(out), time.time() - t0)


def _fetch_finished(cfg):
    for fs in cfg.frame_sets:
        if fs.fetch_log and not ("ALLDONE" in open(fs.fetch_log).read() if os.path.exists(fs.fetch_log) else False):
            return False
    return True


def run(cfg, nproc=None, once=False, depths=None, frames=None):
    nproc = nproc or int(cfg.cores["prep_nproc"])
    sky_threads = int(os.environ.get("SKY_THREADS", cfg.cores["sky_threads"]))
    os.makedirs(cfg.chips_dir, exist_ok=True)
    fr = frames if frames is not None else load_frames(cfg, depths)
    want = list(zip(fr.file_name, fr.raw_dir))
    names = [w[0] for w in want]
    while True:
        done = {os.path.basename(m).replace(".chips.json", ".fits") for m in glob.glob(f"{cfg.chips_dir}/*.chips.json")}
        ready = [(cfg, f, rd, sky_threads) for f, rd in want
                 if f not in done and os.path.exists(f"{rd}/{f}") and not os.path.exists(f"{rd}/{f}.part")]
        if ready:
            with ProcessPoolExecutor(nproc) as ex:
                for f, r in ex.map(prep_frame, ready):
                    if r:
                        print(f"{time.strftime('%H:%M:%S')} {f}: {r[0]} chips kept, {r[1]:.0f} s", flush=True)
            continue
        if len(done & set(names)) == len(names) or _fetch_finished(cfg) or once:
            missing = [f for f in names if f not in done]
            print(f"stage A finished: {len(done & set(names))} of {len(names)} frames; missing {missing[:5]}", flush=True)
            break
        time.sleep(60)
