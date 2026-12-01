"""DOLPHOT tool wrappers and the DOLPHOT parameter set (from prep_dolphot.py of the production run).

LONG-PATH RULE: DOLPHOT tools use fixed-size file-name buffers and segfault on long paths (calcsky dies at about
150 characters). Every tool here is therefore run with ``cwd`` set to the file's directory and a bare file name.
Never pass an absolute path to a DOLPHOT tool.
"""
from __future__ import annotations

import os
import subprocess
from typing import Optional

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import astropy.units as u

# Directory with the DOLPHOT binaries (<prefix>/bin). Set by set_bin_dir(); if None, tools come from $PATH
# (e.g. a conda env whose activate script puts DOLPHOT on PATH).
_BIN_DIR: Optional[str] = None


def set_bin_dir(path: Optional[str]) -> None:
    global _BIN_DIR
    _BIN_DIR = path


def _env():
    env = dict(os.environ)
    if _BIN_DIR:
        env["PATH"] = _BIN_DIR + os.pathsep + env.get("PATH", "")
    return env


# Table 3 of arXiv:2611.10127 + the manual's FitSky=2 recommendations. Keep exactly.
PARAM_LINES = [
    "img_shift = 0 0", "img_xform = 1 0 0",
    "img_RAper = 3", "img_RChi = 3", "img_RSky = 15 35", "img_RSky2 = 4 7",
    "img_RPSF = 15", "img_apsky = 20 35",
    "UseWCS = 2", "Align = 2", "Rotate = 1",
    "SigFind = 4.5", "SigFindMult = 0.85", "SigFinal = 5.0",
    "MaxIT = 25", "PSFPhot = 1", "PSFPhotIt = 2", "FitSky = 2", "SkipSky = 2", "SkySig = 2.25",
    "NoiseMult = 0.125", "FSat = 0.999", "PosStep = 0.25", "RCentroid = 1",
    "SecondPass = 1", "SearchMode = 1", "Force1 = 0",
    "MinSep = 1.5", "RCombine = 1.5", "SigPSF = 5.0",
    "PSFres = 1", "PSFresSpatial = 1", "PSFresKernel = blend",
    "ApCor = 1", "CombineChi = 1", "FlagMask = 4", "NISPvega = 0",
]


# Cheaper pass-1 settings for two-pass runs (HANDOFF_pipeline_improvements.md section 1). Pass 1 is only used to pick
# ~150 bright (S/N >= 25-65), isolated, type-1 PSF/alignment stars (psfstars.select), so faint-source detection, the
# second detection pass, a second PSF-photometry iteration and aperture corrections are not needed there. PSFres, FitSky
# and all alignment parameters are kept: the selection relies on pass-1 sharp and crowd. NOT benchmarked yet; opt in
# with ``two_pass.pass1_overrides: lean`` (or an explicit dict) and check with ``edv compare-psfstars``.
LEAN_PASS1 = {"SecondPass": 0, "PSFPhotIt": 1, "ApCor": 0, "SigFind": 10, "SigFinal": 10}


def override_params(lines, overrides):
    """Replace (or append) ``key = value`` lines. ``overrides``: dict {key: value}; returns the new list of lines."""
    if not overrides:
        return list(lines)
    out, seen = [], set()
    for l in lines:
        k = l.split("=", 1)[0].strip() if "=" in l else None
        if k in overrides:
            out.append(f"{k} = {overrides[k]}")
            seen.add(k)
        else:
            out.append(l)
    return out + [f"{k} = {v}" for k, v in overrides.items() if k not in seen]


def write_param(src, dst, overrides=None, drop_keys=()):
    """Copy a dolphot param file, applying ``overrides`` and dropping lines whose key is in ``drop_keys``."""
    lines = [l for l in open(src).read().splitlines()
             if not ("=" in l and l.split("=", 1)[0].strip() in drop_keys)]
    open(dst, "w").write("\n".join(override_params(lines, overrides)) + "\n")
    return dst


def run(cmd, log=None, cwd=None):
    """Run a tool (bare command name + bare file names, see the long-path rule). Raises RuntimeError on failure."""
    print("+", " ".join(cmd), flush=True)
    r = subprocess.run(cmd, capture_output=True, text=True, cwd=cwd, env=_env())
    out = r.stdout + r.stderr
    if log:
        with open(log, "a") as f:
            f.write("+ " + " ".join(cmd) + "\n" + out)
    if r.returncode != 0:
        raise RuntimeError(f"{cmd[0]} failed ({r.returncode}):\n{out[-2000:]}")
    return out


def mask_and_split(path):
    """vismask/nispmask then splitgroups on one full focal-plane file; the masked file is then removed."""
    tool = "vismask" if "_VIS_" in os.path.basename(path) else "nispmask"
    log = path.replace(".fits", ".prep.log")
    d, f = os.path.split(os.path.abspath(path))
    out = run([tool, f], log, cwd=d)
    run(["splitgroups", f], log, cwd=d)
    os.remove(path)  # masked multi-extension file no longer needed
    return path, tool, out.count("\n")


def chip_overlaps(chip, center, hw_deg):
    """True if the chip and the +-hw_deg box around center overlap. Tests a 15x15 grid of chip pixels against the
    box AND the box corners/centre against the chip (the old corner-only test dropped chips lying inside the box)."""
    h = fits.getheader(chip)
    w = WCS(h)
    ny, nx = h["NAXIS2"], h["NAXIS1"]
    offs = np.array([[0, 0], [1, 1], [1, -1], [-1, 1], [-1, -1]]) * hw_deg
    pts = center.spherical_offsets_by(offs[:, 0] * u.deg, offs[:, 1] * u.deg)
    x, y = w.world_to_pixel(pts)
    if ((x > -0.5) & (x < nx - 0.5) & (y > -0.5) & (y < ny - 0.5)).any():
        return True
    gx, gy = np.meshgrid(np.linspace(0, nx - 1, 15), np.linspace(0, ny - 1, 15))
    s = SkyCoord(*w.pixel_to_world_values(gx.ravel(), gy.ravel()), unit="deg").transform_to(center.skyoffset_frame())
    return bool(((np.abs(s.lon.deg) < hw_deg) & (np.abs(s.lat.deg) < hw_deg)).any())


def calcsky(chip, rin=10, rout=25, step=2, slo=2.25, shi=2.00):
    """calcsky <base> 10 25 2 2.25 2.0 on a chip FITS file (arguments from the manual, keep)."""
    d, base = os.path.split(os.path.abspath(chip[:-5]))
    run(["calcsky", base, str(rin), str(rout), str(step), str(slo), str(shi)], cwd=d)
    return chip


def euclidprocmosaic(ref_name, cwd, log, scale=1960, bkg=0, rn=3.2):
    """euclidprocmosaic <scale> <bkg> <rn> <ref.fits> (bare name, run in cwd). scale = t_exp * gain ~ 560 s * 3.5."""
    return run(["euclidprocmosaic", str(scale), str(bkg), str(rn), ref_name], log, cwd=cwd)
