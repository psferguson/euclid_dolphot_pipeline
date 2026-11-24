"""Stage B: one patch at one depth, in one of two passes.

VISJ  Joint single-pass DOLPHOT run on every VIS and NISP-J chip (of the depth's observations) that overlaps the patch
      run box (core 7.5' + margin on each side). Reference image (img0) = cutout of the patch's MER VIS mosaic, run
      through ``euclidprocmosaic 1960 0 3.2`` and calcsky. Parameters = tools.PARAM_LINES.
      Output: <work>/patches/<name>/<name>.phot (+ .columns, .info, ...) and a DONE marker.
H     Forced warm start on the NISP-H chips only. The source list (``xytfile``: ext chip x y type mag) is built from
      the VIS+J .phot in the same order, with the same reference image (symlinked). With a warm start DOLPHOT does no
      source search and keeps every input star in order, so row i of the H .phot is row i of the VIS+J .phot; the run
      fails if the row counts differ and the merge re-checks the x,y columns.
      Output: <work>/patches_H/<name>/<name>.phot and DONE.

Two-pass VISJ (``two_pass: {enabled: true}``; arXiv:2611.10127 §V): pass 1 is the run above, written as
      ``<name>_p1.phot``; bona fide stars from it (``psfstars.select``) become ``psfstars``/``alignstars`` of pass 2
      (``dolphot_p2.param``, ``psfoff = 0``), a full re-run that refines the PSF residuals, aperture corrections and
      alignment. Pass 2 is written as ``<name>.phot``, so the H pass, the merge and the ASTs read it unchanged (ASTs
      must use ``dolphot_p2.param``). With ``two_pass.pass1_from: <dir>`` an existing single-pass run
      (``<dir>/<name>/<name>.phot`` + DONE, e.g. the production ``patches`` directory) is reused as pass 1: its
      ``ref_vis(.sky).fits`` and .phot are symlinked, so only pass 2 runs. The image list is checked against it.

Chips are not copied: the patch directory holds symlinks into the shared chip pool (stage A). Residual images
written by DOLPHOT are deleted after the run; PSF images (``<name>.phot.<i>.psf.fits``) are kept unless
``keep_psf: false`` (DOLPHOT's FakeStars artificial-star mode re-reads them).  ``runnable()`` says whether every frame touching the patch has finished
stage A (and, for H, whether the VIS+J pass is DONE).
"""
from __future__ import annotations

import glob
import json
import os
import re
import subprocess
import time

import numpy as np
import pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.wcs import WCS
from matplotlib.path import Path

from . import tools
from .frames import load_frames, parse_stc
from .patches import P as PATCH_ARCMIN

CORE = PATCH_ARCMIN / 2          # core half-width [arcmin]
REF_EXTRA_ARCSEC = 20            # reference cutout is the run box + 20"


def box_overlap(ra, dec, cen, hw):
    """Polygon (ra, dec corners) vs the +-hw [deg] box around cen, in cen's tangent frame (sampled test)."""
    fr = cen.skyoffset_frame()
    o = SkyCoord(ra, dec, unit="deg").transform_to(fr)
    x, y = o.lon.deg, o.lat.deg
    poly = Path(np.c_[x, y])
    # sample the polygon interior (bilinear in the corners) and the box
    s, t = np.meshgrid(np.linspace(0, 1, 12), np.linspace(0, 1, 12))
    s, t = s.ravel(), t.ravel()
    if len(x) == 4:
        px = (1 - s) * (1 - t) * x[0] + s * (1 - t) * x[1] + s * t * x[2] + (1 - s) * t * x[3]
        py = (1 - s) * (1 - t) * y[0] + s * (1 - t) * y[1] + s * t * y[2] + (1 - s) * t * y[3]
        if ((np.abs(px) < hw) & (np.abs(py) < hw)).any():
            return True
    bx, by = (2 * s - 1) * hw, (2 * t - 1) * hw
    return bool(poly.contains_points(np.c_[bx, by]).any())


class PatchRunner:
    """All per-(config, depth) state for stage B: the patch table, frame footprints and caches."""

    def __init__(self, cfg, depth=None):
        self.cfg = cfg
        self.depth = cfg.depth(depth)
        self.patches = pd.read_csv(cfg.patches_csv)
        fr = load_frames(cfg)
        if self.depth.observations is not None:
            fr = fr[fr.observation_id.isin(self.depth.observations)]
        self.frames = fr.reset_index(drop=True)
        self.polys = {f: parse_stc(s) for f, s in zip(self.frames.file_name, self.frames.stc_s)}
        # cheap prefilter for frames_needed: frame centre and radius (deg)
        self._fc = {}
        for f, v in self.polys.items():
            ra0 = float(np.degrees(np.arctan2(np.sin(np.radians(v[:, 0])).mean(), np.cos(np.radians(v[:, 0])).mean())))
            de0 = float(v[:, 1].mean())
            dx = ((v[:, 0] - ra0 + 180) % 360 - 180) * np.cos(np.radians(de0))
            self._fc[f] = (ra0, de0, float(np.max(np.hypot(dx, v[:, 1] - de0))))
        self._frames_cache, self._chips_cache = {}, {}
        tools.set_bin_dir(cfg.bin_dir)

    # -- geometry ---------------------------------------------------------------------------------------------
    def row(self, name):
        return self.patches[self.patches.name == name].iloc[0]

    def hw(self, name):
        """run-box half width [deg] = core + margin"""
        return (CORE + self.cfg.margin(name)) / 60

    def refsize(self, name):
        return 2 * (CORE + self.cfg.margin(name)) * 60 + REF_EXTRA_ARCSEC     # arcsec

    def pdir(self, name, band):
        return f"{self.depth.work_dir}/{'patches' if band == 'VISJ' else 'patches_H'}/{name}"

    # -- which frames / chips ---------------------------------------------------------------------------------
    def frames_needed(self, name, band):
        key = (name, band)
        if key not in self._frames_cache:
            r = self.row(name)
            cen = SkyCoord(r.ra, r.dec, unit="deg")
            sel = self.frames[self.frames.filter_name.isin(self.cfg.bands[band])]
            pad = float(self.cfg.frame_pad[band])
            hwp = self.hw(name) * pad * 1.5

            def near(f):
                ra0, de0, rad = self._fc[f]
                d = np.hypot(((r.ra - ra0 + 180) % 360 - 180) * np.cos(np.radians(r.dec)), r.dec - de0)
                return d < rad + hwp + 0.02
            self._frames_cache[key] = tuple(f for f in sel.file_name if near(f) and
                                            box_overlap(self.polys[f][:, 0], self.polys[f][:, 1], cen,
                                                           self.hw(name) * pad))
        return self._frames_cache[key]

    def _marker(self, f):
        return f"{self.cfg.chips_dir}/{f.replace('.fits', '.chips.json')}"

    def runnable(self, name, band):
        if band == "VISJ" and not os.path.exists(f"{self.pdir(name, 'VISJ')}/ref_vis.fits") and \
                not os.path.exists(f"{self.cfg.mosaic_dir}/{self.row(name).mosaic}"):
            return False           # reference mosaic not downloaded yet (fetch writes <file>.part until complete)
        if band == "H" and not os.path.exists(f"{self.pdir(name, 'VISJ')}/DONE"):
            return False
        return all(os.path.exists(self._marker(f)) for f in self.frames_needed(name, band))

    def chips_for(self, name, band):
        r = self.row(name)
        cen = SkyCoord(r.ra, r.dec, unit="deg")
        chips = []
        for f in self.frames_needed(name, band):
            for c in json.load(open(self._marker(f))):
                if box_overlap(c["ra"], c["dec"], cen, self.hw(name)):
                    chips.append(c["chip"])
        chips = sorted(chips)
        if not chips:
            raise RuntimeError(f"{name}/{self.depth.name}/{band}: no chips")
        if len(chips) + 1 > self.cfg.maxnimg:
            raise RuntimeError(f"{name}/{self.depth.name}/{band}: {len(chips)} chips > MAXNIMG-1 "
                               f"({self.cfg.maxnimg - 1}); rebuild DOLPHOT with a larger MAXNIMG")
        return chips

    # -- setup + run ------------------------------------------------------------------------------------------
    def setup(self, name, band):
        cfg = self.cfg
        r = self.row(name)
        cen = SkyCoord(r.ra, r.dec, unit="deg")
        d = self.pdir(name, band)
        os.makedirs(d, exist_ok=True)
        chips = self.chips_for(name, band)
        for c in chips:
            for ext in (".fits", ".sky.fits"):
                if not os.path.lexists(f"{d}/{c}{ext}"):
                    os.symlink(f"{cfg.chips_dir}/{c}{ext}", f"{d}/{c}{ext}")
        extra, nin = [], None
        if band == "VISJ":
            if not os.path.exists(f"{d}/ref_vis.sky.fits"):
                with fits.open(f"{cfg.mosaic_dir}/{r.mosaic}", memmap=True) as h:
                    cut = Cutout2D(h[0].data, cen, self.refsize(name) * u.arcsec, wcs=WCS(h[0].header), copy=True,
                                   mode="partial", fill_value=0.0)
                    hdr = h[0].header.copy()
                    hdr.update(cut.wcs.to_header())
                    fits.PrimaryHDU(cut.data.astype(np.float32), hdr).writeto(f"{d}/ref_vis.fits", overwrite=True)
                rf = cfg.ref
                tools.euclidprocmosaic("ref_vis.fits", d, f"{d}/prep.log", rf["scale"], rf["bkg"], rf["rn"])
                tools.calcsky(f"{d}/ref_vis.fits")
        else:
            pj = self.pdir(name, "VISJ")
            for ext in (".fits", ".sky.fits"):
                if not os.path.lexists(f"{d}/ref_vis{ext}"):
                    os.symlink(f"{pj}/ref_vis{ext}", f"{d}/ref_vis{ext}")
            # warm-start list: ext chip x y type mag (mag unused for a plain warm start)
            j = pd.read_csv(f"{pj}/{name}.phot", sep=r"\s+", header=None, usecols=[0, 1, 2, 3, 10])
            j.columns = ["e", "c", "x", "y", "t"]
            with open(f"{d}/{name}.xyt", "w") as fo:
                for e, c, x, y, t in j.itertuples(index=False):
                    fo.write(f"{e} {c} {x:.3f} {y:.3f} {t} 99.0\n")
            extra, nin = [f"xytfile = {name}.xyt"], len(j)
        lines = ([f"Nimg = {len(chips)}", "img0_file = ref_vis"]
                 + [f"img{i}_file = {c}" for i, c in enumerate(chips, 1)] + tools.PARAM_LINES + extra)
        open(f"{d}/dolphot.param", "w").write("\n".join(lines) + "\n")
        json.dump(dict(name=name, depth=self.depth.name, band=band, obs=self.depth.observations,
                       ra=float(r.ra), dec=float(r.dec), tile=int(r.tile), ix=int(r.ix), iy=int(r.iy),
                       core_arcmin=CORE, margin_arcmin=cfg.margin(name), nimg=len(chips), nstar_in=nin,
                       nvis=sum("_VIS_" in c for c in chips),
                       nvis_short=sum("_VIS_" in c and "-2-0000000" in c for c in chips),
                       nj=sum("_J-" in c for c in chips), nh=sum("_H-" in c for c in chips)),
                  open(f"{d}/patch.json", "w"))
        return d, len(chips), nin

    def run(self, name, band="VISJ", threads=None):
        threads = threads or int(self.cfg.cores["threads"])
        d = self.pdir(name, band)
        if os.path.exists(f"{d}/DONE"):
            return "done"
        t0 = time.time()
        two = band == "VISJ" and self.cfg.two_pass.get("enabled", False)
        if two and self.cfg.two_pass.get("pass1_from"):
            self._link_pass1(name, d)                 # before setup: setup then keeps the linked reference image
        d, n, nin = self.setup(name, band)
        env = dict(os.environ, OMP_NUM_THREADS=str(threads))
        param, note = "dolphot.param", ""
        if two:
            note = " " + self._pass1_and_psfstars(name, d, env)
            param = "dolphot_p2.param"
        # cwd = patch dir and bare file names (long-path rule); only argv[0] is absolute
        with open(f"{d}/{name}.log", "w") as lg:
            rc = subprocess.run([self.cfg.dolphot_bin, f"{name}.phot", f"-p{param}"], cwd=d, stdout=lg,
                                stderr=subprocess.STDOUT, env=env).returncode
        if rc != 0 or not os.path.exists(f"{d}/{name}.phot"):
            raise RuntimeError(f"{name}/{self.depth.name}/{band}: dolphot rc={rc}, see {d}/{name}.log")
        rm = glob.glob(f"{d}/{name}.phot.*.res.fits")                  # residual images: large, never needed
        if not self.cfg.keep_psf:                                       # PSF images: needed by FakeStars (keep_psf)
            rm += glob.glob(f"{d}/{name}.phot.*.psf.fits")
        for f in rm:
            os.remove(f)
        nout = sum(1 for _ in open(f"{d}/{name}.phot"))
        if nin is not None and nout != nin:
            raise RuntimeError(f"{name}/{self.depth.name}/H: {nout} H rows != {nin} input stars")
        msg = f"nimg={n} nstar={nout} wall={time.time() - t0:.0f}s threads={threads}{note}"
        open(f"{d}/DONE", "w").write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} {msg}\n")
        return msg

    # -- two-pass helpers -------------------------------------------------------------------------------------
    def _link_pass1(self, name, d):
        """Reuse an existing single-pass run as pass 1: symlink its reference image and .phot into ``d``."""
        p1 = os.path.realpath(f"{self.cfg.two_pass['pass1_from']}/{name}")
        if not os.path.exists(f"{p1}/DONE"):
            raise RuntimeError(f"{name}: two_pass.pass1_from has no finished run ({p1}/DONE missing)")
        os.makedirs(d, exist_ok=True)
        for src, dst in [("ref_vis.fits", "ref_vis.fits"), ("ref_vis.sky.fits", "ref_vis.sky.fits"),
                         (f"{name}.phot", f"{name}_p1.phot"), (f"{name}.phot.columns", f"{name}_p1.phot.columns")]:
            if not os.path.lexists(f"{d}/{dst}"):
                os.symlink(os.path.realpath(f"{p1}/{src}"), f"{d}/{dst}")

    def _pass1_and_psfstars(self, name, d, env):
        """Pass 1 (unless reused), PSF-star selection and dolphot_p2.param. Returns a note for the DONE line."""
        from . import psfstars
        tp = self.cfg.two_pass
        if tp.get("pass1_from"):
            p1 = os.path.realpath(f"{tp['pass1_from']}/{name}")
            img = lambda f: [l.split("=", 1)[1].strip() for l in open(f) if re.match(r"^\s*img\d+_file\s*=", l)]
            if img(f"{d}/dolphot.param") != img(f"{p1}/dolphot.param"):
                raise RuntimeError(f"{name}: image list differs from the pass-1 run in {p1} (margin/frames changed?)")
            src = f"pass1=linked:{p1}"
        else:
            if not os.path.exists(f"{d}/P1DONE"):
                with open(f"{d}/{name}_p1.log", "w") as lg:
                    rc = subprocess.run([self.cfg.dolphot_bin, f"{name}_p1.phot", "-pdolphot.param"], cwd=d, stdout=lg,
                                        stderr=subprocess.STDOUT, env=env).returncode
                if rc != 0 or not os.path.exists(f"{d}/{name}_p1.phot"):
                    raise RuntimeError(f"{name}: pass 1 dolphot rc={rc}, see {d}/{name}_p1.log")
                for f in glob.glob(f"{d}/{name}_p1.phot.*.res.fits") + glob.glob(f"{d}/{name}_p1.phot.*.psf.fits"):
                    os.remove(f)
                open(f"{d}/P1DONE", "w").write(time.strftime("%Y-%m-%d %H:%M:%S") + "\n")
            src = "pass1=own"
        coo = f"{name}_psfstars.coo"
        nps, smin, txt = psfstars.select(f"{d}/{name}_p1.phot", f"{d}/{coo}", **tp)
        open(f"{d}/{name}_psfstars.log", "w").write(txt + "\n")
        if nps < int(tp.get("min_stars", 10)):
            raise RuntimeError(f"{name}: only {nps} PSF stars from pass 1 (min_stars {tp.get('min_stars', 10)}); "
                               f"see {d}/{name}_psfstars.log")
        psfstars.pass2_param(f"{d}/dolphot.param", f"{d}/dolphot_p2.param", coo)
        return f"{src} psfstars={nps} (S/N>={smin})"
