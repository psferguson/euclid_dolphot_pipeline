"""Stage B: one patch at one depth, in one role ("band": the joint VISJ run or a forced warm-start run).

VISJ  Joint DOLPHOT run on every VIS and NISP-J chip (of the depth's observations) that overlaps the patch run box
      (core 7.5' + margin on each side). Reference image (img0) = cutout of the patch's MER VIS mosaic, run through
      ``euclidprocmosaic 1960 0 3.2`` and calcsky. Parameters = tools.PARAM_LINES.
      Output: <work>/patches/<name>/<name>.phot (+ .columns, .info, ...) and a DONE marker.
H     (and any other forced role, e.g. Y) Forced warm start on that role's chips only. The source list (``xytfile``:
      ext chip x y type mag) is built from the VISJ .phot in the same order, with the same reference image (symlinked).
      With a warm start DOLPHOT does no source search and keeps every input star in order, so row i of the forced .phot
      is row i of the VISJ .phot; the run fails if the row counts differ and the merge re-checks the x,y columns.
      Output: <work>/patches_H/<name>/ (patches_<role>/ for other roles) and DONE.

Two-pass VISJ (``two_pass: {enabled: true}``; arXiv:2611.10127 §V)
      Pass 1 writes ``<name>_p1.phot``; bona fide stars from it (``psfstars.select``) become ``psfstars``/``alignstars``
      of pass 2 (``dolphot_p2.param``, ``psfoff = 0``), a full re-run that refines the PSF residuals, aperture
      corrections and alignment. Pass 2 is written as ``<name>.phot``, so the forced passes, the merge and the ASTs read
      it unchanged (ASTs must use ``dolphot_p2.param``).
      LEAN PASS 1. Pass 2 consumes nothing from pass 1 except the ``ext chip x y`` list of ~150 PSF stars (it re-derives
      PSF residuals, aperture corrections and alignment itself; its param file differs from pass 1's only in psfstars,
      alignstars, psfoff). So pass 1 runs inside the same task (no forced passes, no merge, no science columns for it),
      its residual/PSF images are deleted at once, and its .phot is deleted when the patch is DONE
      (``two_pass.keep_pass1: false``, the default). ``two_pass.pass1_overrides`` (a dict, or ``lean`` =
      tools.LEAN_PASS1) writes ``dolphot_p1.param`` with cheaper settings for pass 1 only; the default (none) keeps
      pass 1 identical to a single-pass run. P1DONE records the overrides used; a change of overrides reruns pass 1.
      ``two_pass.pass1_from: <dir>`` reuses an existing single-pass run as pass 1 instead (its ``ref_vis(.sky).fits``
      and .phot are symlinked; the image list is checked against it).
      Too few PSF stars (< ``min_stars`` after the relaxation steps): with ``two_pass.fallback_to_single_pass: true``
      (default) the patch is published as single-pass photometry (pass = 1 in provenance.json, the DONE line and the
      merged catalogue) instead of failing; the pass-1 .phot is reused when pass 1 ran with the standard parameters,
      otherwise a standard single-pass run is made.

Retries. A failed attempt is recorded in ``attempts.json`` (and a FAILED marker); the next call applies the next step of
``cfg.retry_steps(band)`` (config.DEFAULT_RETRY: other margin, single-pass fallback, dropping badly aligned images from a
forced pass, parameter overrides). The queue decides how often to call (queue.py); a task whose steps are used up gets
a GAVEUP marker.

Provenance. Every DONE patch has ``provenance.json``: pass, fallback, attempt and retry step, margin, images (and those
excluded), stars, wall and CPU time (core-h of the DOLPHOT children), threads, host, code version, DOLPHOT dir, md5 of
every param file used, pass-1 source and overrides.

Chips are not copied: the patch directory holds symlinks into the shared chip pool (stage A). Residual images written by
DOLPHOT are deleted after the run; PSF images (``<name>.phot.<i>.psf.fits``) are kept unless ``keep_psf: false``
(DOLPHOT's FakeStars artificial-star mode re-reads them). ``runnable()`` says whether every frame touching the patch has
finished stage A (and, for a forced role, whether the VISJ pass is DONE).
"""
from __future__ import annotations

import glob
import hashlib
import json
import os
import re
import resource
import shutil
import socket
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
KEEP_ON_RESET = ("attempts.json", "run.log", "condor.out", "condor.err", "condor.log")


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


def param_lines(cfg, band, chips, extra=()):
    """Lines of a patch's main dolphot.param: images, tools.PARAM_LINES, ``extra`` (e.g. the warm-start xytfile), then
    for a forced role the config's ``forced_overrides`` (Config.forced_params). VISJ always gets PARAM_LINES unchanged."""
    lines = ([f"Nimg = {len(chips)}", "img0_file = ref_vis"] + [f"img{i}_file = {c}" for i, c in enumerate(chips, 1)]
             + tools.PARAM_LINES + list(extra))
    if band != "VISJ":
        lines = tools.override_params(lines, cfg.forced_params(band))
    return lines


def role_dir(band):
    """Sub-directory of a role: patches (VISJ), patches_H (H, historical name), patches_<role> otherwise."""
    return "patches" if band == "VISJ" else f"patches_{band}"


_CODE = None


def code_version():
    """git commit (+dirty flag) of the package checkout, cached; 'unknown' outside git."""
    global _CODE
    if _CODE is None:
        here = os.path.dirname(os.path.abspath(__file__))
        try:
            h = subprocess.run(["git", "-C", here, "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                               timeout=10).stdout.strip()
            dirty = subprocess.run(["git", "-C", here, "status", "--porcelain", "--", "."], capture_output=True, text=True,
                                   timeout=10).stdout.strip()
            _CODE = (h + ("+dirty" if dirty else "")) if h else "unknown"
        except Exception:
            _CODE = "unknown"
    return _CODE


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest() if os.path.exists(path) else None


def matched_per_image(log, param):
    """{chip name: matched alignment stars} from a DOLPHOT log ('image N: M matched, ...') and its param file."""
    if not (os.path.exists(log) and os.path.exists(param)):
        return {}
    img = {int(m.group(1)): m.group(2).strip() for l in open(param)
           if (m := re.match(r"^\s*img(\d+)_file\s*=\s*(\S+)", l))}
    out = {}
    for l in open(log, errors="replace"):
        m = re.match(r"^image (\d+): (\d+) matched", l)
        if m and int(m.group(1)) in img:
            out[img[int(m.group(1))]] = int(m.group(2))
    return out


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

    def hw(self, name, margin=None):
        """run-box half width [deg] = core + margin"""
        return (CORE + (self.cfg.margin(name) if margin is None else float(margin))) / 60

    def refsize(self, name, margin=None):
        return 2 * (CORE + (self.cfg.margin(name) if margin is None else float(margin))) * 60 + REF_EXTRA_ARCSEC  # arcsec

    def pdir(self, name, band):
        return f"{self.depth.work_dir}/{role_dir(band)}/{name}"

    # -- which frames / chips ---------------------------------------------------------------------------------
    def frames_needed(self, name, band):
        """Frames touching the run box (at the configured margin) times frame_pad. A retry with a larger margin uses
        the chips of these frames only (frame_pad >= 1 leaves room; a frame touching only the extra margin is missed)."""
        key = (name, band)
        if key not in self._frames_cache:
            r = self.row(name)
            cen = SkyCoord(r.ra, r.dec, unit="deg")
            sel = self.frames[self.frames.filter_name.isin(self.cfg.bands[band])]
            pad = float(self.cfg.frame_pad.get(band, 1.2))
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
        if band != "VISJ" and not os.path.exists(f"{self.pdir(name, 'VISJ')}/DONE"):
            return False
        tp = self.cfg.two_pass
        if band == "VISJ" and tp.get("enabled") and tp.get("pass1_from") and \
                not os.path.exists(f"{tp['pass1_from']}/{name}/DONE"):
            return False           # the linked single-pass run has not finished this patch yet
        return all(os.path.exists(self._marker(f)) for f in self.frames_needed(name, band))

    def chips_for(self, name, band, margin=None, exclude=()):
        r = self.row(name)
        cen = SkyCoord(r.ra, r.dec, unit="deg")
        chips = []
        for f in self.frames_needed(name, band):
            for c in json.load(open(self._marker(f))):
                if c["chip"] not in exclude and box_overlap(c["ra"], c["dec"], cen, self.hw(name, margin)):
                    chips.append(c["chip"])
        chips = sorted(chips)
        if not chips:
            raise RuntimeError(f"{name}/{self.depth.name}/{band}: no chips")
        if len(chips) + 1 > self.cfg.maxnimg:
            raise RuntimeError(f"{name}/{self.depth.name}/{band}: {len(chips)} chips > MAXNIMG-1 "
                               f"({self.cfg.maxnimg - 1}); rebuild DOLPHOT with a larger MAXNIMG")
        return chips

    # -- task state -------------------------------------------------------------------------------------------
    def attempts(self, name, band):
        p = f"{self.pdir(name, band)}/attempts.json"
        return json.load(open(p)) if os.path.exists(p) else []

    def gave_up(self, name, band):
        return os.path.exists(f"{self.pdir(name, band)}/GAVEUP")

    def n_retries(self, band):
        return len(self.cfg.retry_steps(band))

    # -- setup + run ------------------------------------------------------------------------------------------
    def setup(self, name, band, margin=None, exclude=()):
        cfg = self.cfg
        r = self.row(name)
        cen = SkyCoord(r.ra, r.dec, unit="deg")
        d = self.pdir(name, band)
        os.makedirs(d, exist_ok=True)
        chips = self.chips_for(name, band, margin, exclude)
        for c in chips:
            for ext in (".fits", ".sky.fits"):
                if not os.path.lexists(f"{d}/{c}{ext}"):
                    os.symlink(f"{cfg.chips_dir}/{c}{ext}", f"{d}/{c}{ext}")
        extra, nin = [], None
        if band == "VISJ":
            if not os.path.exists(f"{d}/ref_vis.sky.fits"):
                with fits.open(f"{cfg.mosaic_dir}/{r.mosaic}", memmap=True) as h:
                    cut = Cutout2D(h[0].data, cen, self.refsize(name, margin) * u.arcsec, wcs=WCS(h[0].header), copy=True,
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
        open(f"{d}/dolphot.param", "w").write("\n".join(param_lines(cfg, band, chips, extra)) + "\n")
        mg = cfg.margin(name) if margin is None else float(margin)
        json.dump(dict(name=name, depth=self.depth.name, band=band, obs=self.depth.observations,
                       ra=float(r.ra), dec=float(r.dec), tile=int(r.tile), ix=int(r.ix), iy=int(r.iy),
                       core_arcmin=CORE, margin_arcmin=mg, nimg=len(chips), nstar_in=nin,
                       nvis=sum("_VIS_" in c for c in chips),
                       nvis_short=sum("_VIS_" in c and "-2-0000000" in c for c in chips),
                       nj=sum("_J-" in c for c in chips), nh=sum("_H-" in c for c in chips),
                       ny=sum("_Y-" in c for c in chips), excluded=sorted(exclude)),
                  open(f"{d}/patch.json", "w"))
        return d, len(chips), nin

    def _dolphot(self, d, out, param, log, env):
        with open(f"{d}/{log}", "w") as lg:
            return subprocess.run([self.cfg.dolphot_bin, out, f"-p{param}"], cwd=d, stdout=lg,
                                  stderr=subprocess.STDOUT, env=env).returncode

    def _reset(self, d, k, full):
        """Before attempt k (k >= 1): archive the failed attempt's log and params as attempt<k-1>_*; with ``full`` also
        remove every other file (chip links, reference image, outputs) so that setup starts afresh."""
        if not os.path.isdir(d):
            return
        for f in glob.glob(f"{d}/*.log") + glob.glob(f"{d}/*.param"):
            b = os.path.basename(f)
            if b in KEEP_ON_RESET or b.startswith("attempt"):
                continue
            shutil.move(f, f"{d}/attempt{k - 1}_{b}")
        if full:
            for f in os.listdir(d):
                if f in KEEP_ON_RESET or f.startswith("attempt"):
                    continue
                p = f"{d}/{f}"
                if os.path.isdir(p) and not os.path.islink(p):
                    shutil.rmtree(p)
                else:
                    os.remove(p)

    def run(self, name, band="VISJ", threads=None):
        threads = threads or int(self.cfg.cores["threads"])
        d = self.pdir(name, band)
        if os.path.exists(f"{d}/DONE"):
            return "done"
        os.makedirs(d, exist_ok=True)
        for m in ("FAILED", "GAVEUP"):
            if os.path.exists(f"{d}/{m}"):
                os.remove(f"{d}/{m}")
        hist = self.attempts(name, band)
        k = len(hist)
        steps = self.cfg.retry_steps(band)
        step = dict(steps[min(k, len(steps)) - 1]) if (k and steps) else {}
        if k:
            prev_margin = hist[-1].get("margin")
            new_margin = step.get("margin_arcmin", self.cfg.margin(name))
            full = bool(step.get("min_matched")) or (prev_margin is not None and float(prev_margin) != float(new_margin)) \
                or ("margin_arcmin" in step and prev_margin is None)
            self._reset(d, k, full)
        rec = dict(attempt=k, step=step, time=time.strftime("%Y-%m-%d %H:%M:%S"), host=socket.gethostname(),
                   margin=step.get("margin_arcmin", self.cfg.margin(name)))
        try:
            msg = self._attempt(name, band, threads, d, k, step, hist)
        except BaseException as e:
            rec["error"] = str(e)[:800]
            json.dump(hist + [rec], open(f"{d}/attempts.json", "w"), indent=1)
            open(f"{d}/FAILED", "w").write(f"{rec['time']} attempt {k}: {rec['error'][:300]}\n")
            raise
        return msg

    def _attempt(self, name, band, threads, d, k, step, hist):
        cfg, tp = self.cfg, self.cfg.two_pass
        t0 = time.time()
        ru0 = resource.getrusage(resource.RUSAGE_CHILDREN)
        two = band == "VISJ" and tp.get("enabled", False)
        single = bool(step.get("single_pass")) and two
        margin = step.get("margin_arcmin")
        notes = []
        if two and tp.get("pass1_from") and margin is not None:
            notes.append(f"margin step {margin} ignored (pass1_from fixes the image list)")
            margin = None
        exclude = set()
        for h in hist:
            exclude |= set(h.get("excluded") or [])
        if band != "VISJ" and step.get("min_matched") and k:
            mm = matched_per_image(f"{d}/attempt{k - 1}_{name}.log", f"{d}/attempt{k - 1}_dolphot.param")
            bad = {c for c, m in mm.items() if m < int(step["min_matched"])}
            if mm:
                notes.append(f"excluded {len(bad)} images with < {step['min_matched']} matched stars")
            else:
                notes.append("min_matched: no alignment lines in the failed log, nothing excluded")
            exclude |= bad
        if two and tp.get("pass1_from"):
            self._link_pass1(name, d)                 # before setup: setup then keeps the linked reference image
        d, n, nin = self.setup(name, band, margin, exclude)
        env = dict(os.environ, OMP_NUM_THREADS=str(threads))
        prov = dict(name=name, depth=self.depth.name, band=band, field=cfg.name, config=cfg.path, attempt=k, step=step,
                    margin_arcmin=cfg.margin(name) if margin is None else float(margin), nimg=n,
                    excluded=sorted(exclude), threads=threads, host=socket.gethostname(), code=code_version(),
                    dolphot_dir=cfg.dolphot_dir, keep_psf=cfg.keep_psf, two_pass=bool(two))
        if band != "VISJ" and cfg.forced_params(band):
            prov["forced_overrides"] = cfg.forced_params(band)
        param, reuse_p1 = "dolphot.param", False
        if band == "VISJ":
            prov["pass"] = 2 if two else 1
        else:   # a forced pass inherits the pass of the VISJ list it was forced on
            pv = f"{self.pdir(name, 'VISJ')}/provenance.json"
            prov["pass"] = json.load(open(pv)).get("pass") if os.path.exists(pv) else (2 if tp.get("enabled") else 1)
        if two:
            p1 = self._pass1(name, d, env)
            prov["pass1"] = p1
            if not single:
                nps, smin, txt = self._psfstars(name, d)
                prov.update(psfstars=nps, psfstars_snr=smin)
                if nps < int(tp.get("min_stars", 10)):
                    if not tp.get("fallback_to_single_pass", True):
                        raise RuntimeError(f"{name}: only {nps} PSF stars from pass 1 (min_stars {tp.get('min_stars', 10)}); "
                                           f"see {d}/{name}_psfstars.log")
                    single = True
                    prov["fallback"] = f"too_few_psfstars ({nps})"
                else:
                    from . import psfstars
                    psfstars.pass2_param(f"{d}/dolphot.param", f"{d}/dolphot_p2.param", f"{name}_psfstars.coo")
                    param = "dolphot_p2.param"
            if single:
                prov["pass"] = 1
                prov.setdefault("fallback", "retry_step_single_pass")
                reuse_p1 = p1["standard"] and not step.get("overrides") and os.path.exists(f"{d}/{name}_p1.phot")
        if step.get("overrides") and not reuse_p1:
            tools.write_param(f"{d}/{param}", f"{d}/dolphot_retry.param", step["overrides"])
            param = "dolphot_retry.param"
        if reuse_p1:     # single-pass fallback from a standard pass 1: its .phot is the single-pass photometry
            for ext in ("", ".columns", ".info", ".apcor", ".psfs", ".warnings"):
                src = f"{d}/{name}_p1.phot{ext}"
                if os.path.exists(src):
                    shutil.copyfile(os.path.realpath(src), f"{d}/{name}.phot{ext}")
            prov["param"] = {"dolphot.param": md5(f"{d}/dolphot.param")}
            prov["ast_param"] = "dolphot.param (PSF files of pass 1 not kept: rerun the patch before ASTs)"
            notes.append("single-pass photometry = pass 1 (reused)")
        else:
            rc = self._dolphot(d, f"{name}.phot", param, f"{name}.log", env)
            if rc != 0 or not os.path.exists(f"{d}/{name}.phot"):
                raise RuntimeError(f"{name}/{self.depth.name}/{band}: dolphot rc={rc}, see {d}/{name}.log")
            prov["param"] = {param: md5(f"{d}/{param}")}
            prov["ast_param"] = param
        rm = glob.glob(f"{d}/{name}.phot.*.res.fits")                  # residual images: large, never needed
        if not cfg.keep_psf:                                            # PSF images: needed by FakeStars (keep_psf)
            rm += glob.glob(f"{d}/{name}.phot.*.psf.fits")
        for f in rm:
            os.remove(f)
        nout = sum(1 for _ in open(f"{d}/{name}.phot"))
        if nin is not None and nout != nin:
            raise RuntimeError(f"{name}/{self.depth.name}/{band}: {nout} forced rows != {nin} input stars")
        ru1 = resource.getrusage(resource.RUSAGE_CHILDREN)
        wall = time.time() - t0
        cpu = (ru1.ru_utime - ru0.ru_utime) + (ru1.ru_stime - ru0.ru_stime)
        prov.update(nstar=nout, nstar_in=nin, wall_s=round(wall), cpu_core_h=round(cpu / 3600, 3), notes=notes,
                    finished=time.strftime("%Y-%m-%d %H:%M:%S"))
        json.dump(prov, open(f"{d}/provenance.json", "w"), indent=1)
        msg = (f"nimg={n} nstar={nout} wall={wall:.0f}s threads={threads} cpu={cpu / 3600:.2f}core-h pass={prov['pass']}"
               + (f" attempt={k}" if k else "") + (f" fallback={prov['fallback']}" if prov.get("fallback") else "")
               + (f" psfstars={prov['psfstars']} (S/N>={prov['psfstars_snr']})" if "psfstars" in prov else "")
               + (f" pass1={prov['pass1']['src']}" if "pass1" in prov else ""))
        open(f"{d}/DONE", "w").write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} {msg}\n")
        self._cleanup(name, d, two)
        return msg

    def _cleanup(self, name, d, two):
        """After DONE: drop the pass-1 photometry (pass 2 has consumed its PSF-star list) unless two_pass.keep_pass1."""
        if two and not self.cfg.two_pass.get("keep_pass1", False):
            for f in glob.glob(f"{d}/{name}_p1.phot*"):
                os.remove(f)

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

    def _pass1(self, name, d, env):
        """Pass 1 (unless reused or already done with the same overrides). Returns a provenance dict; ``standard`` is
        True when pass 1 used exactly the single-pass parameters (its .phot is then valid single-pass photometry)."""
        tp = self.cfg.two_pass
        if tp.get("pass1_from"):
            p1 = os.path.realpath(f"{tp['pass1_from']}/{name}")
            img = lambda f: [l.split("=", 1)[1].strip() for l in open(f) if re.match(r"^\s*img\d+_file\s*=", l)]
            if img(f"{d}/dolphot.param") != img(f"{p1}/dolphot.param"):
                raise RuntimeError(f"{name}: image list differs from the pass-1 run in {p1} (margin/frames changed?)")
            return dict(src=f"linked:{p1}", overrides={}, standard=True)
        ov = dict(tp.get("pass1_overrides") or {})
        sig = json.dumps(ov, sort_keys=True)
        rec = None
        if os.path.exists(f"{d}/P1DONE") and os.path.exists(f"{d}/{name}_p1.phot"):
            txt = open(f"{d}/P1DONE").read()
            try:
                rec = json.loads(txt)
            except ValueError:
                rec = dict(time=txt.strip(), overrides={})       # written by the pre-lean code: standard pass 1
            if json.dumps(rec.get("overrides") or {}, sort_keys=True) != sig:
                rec = None                                        # overrides changed: rerun pass 1
        if rec is None:
            t0 = time.time()
            ru0 = resource.getrusage(resource.RUSAGE_CHILDREN)
            param = "dolphot.param"
            if ov:
                tools.write_param(f"{d}/dolphot.param", f"{d}/dolphot_p1.param", ov)
                param = "dolphot_p1.param"
            rc = self._dolphot(d, f"{name}_p1.phot", param, f"{name}_p1.log", env)
            if rc != 0 or not os.path.exists(f"{d}/{name}_p1.phot"):
                raise RuntimeError(f"{name}: pass 1 dolphot rc={rc}, see {d}/{name}_p1.log")
            for f in glob.glob(f"{d}/{name}_p1.phot.*.res.fits") + glob.glob(f"{d}/{name}_p1.phot.*.psf.fits"):
                os.remove(f)
            ru1 = resource.getrusage(resource.RUSAGE_CHILDREN)
            rec = dict(time=time.strftime("%Y-%m-%d %H:%M:%S"), overrides=ov, param=param, param_md5=md5(f"{d}/{param}"),
                       wall_s=round(time.time() - t0),
                       cpu_core_h=round(((ru1.ru_utime - ru0.ru_utime) + (ru1.ru_stime - ru0.ru_stime)) / 3600, 3))
            json.dump(rec, open(f"{d}/P1DONE", "w"))
        return dict(src="own" + ("(lean)" if ov else ""), standard=not ov, **rec)

    def _psfstars(self, name, d):
        from . import psfstars
        coo = f"{name}_psfstars.coo"
        nps, smin, txt = psfstars.select(f"{d}/{name}_p1.phot", f"{d}/{coo}", **self.cfg.two_pass)
        open(f"{d}/{name}_psfstars.log", "w").write(txt + "\n")
        return nps, smin, txt
