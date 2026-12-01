"""Artificial-star test (AST) setup for a subset of patches. Port of the project's scripts/ast_tools.py (Eri VI / Ret II
ASTs, handoff/ssi/HANDOFF_SSI.md); nothing here runs DOLPHOT unless ``run_chunk`` is called.

Config ``ast:``
  enabled      false     also makes the streaming clean-up keep the frames of the AST patches (``keep_frames``, default
                         true), so the ASTs need no ``edv restage``
  patches      []        explicit patch names; otherwise ``n_patches`` are chosen by farthest-point sampling over the
                         layout, starting from the patch nearest the field centre (only patches with region_frac >=
                         ``min_region_frac`` where the layout has it), so they spread over the field
  n_patches    3
  nfake        10000     fakes per patch, written in chunks of ``chunk`` (1000) lines
  imag         [20, 28.5]   I_E uniform;  colour [-0.5, 1.5]: I_E - NISP uniform (same colour for every NISP band)
  seed         1
``edv ast-setup --config C [--depth D]`` writes, in each chosen patch's VISJ directory (which must be DONE and must
still have its chip links resolving and its PSF files, i.e. ``keep_psf: true``): ``fake_in_<k>.txt`` (``ext chip x y
<NISP mags> <VIS mag>``, the order DOLPHOT's FakeStars reads them), ``fake_in_all.csv`` and ``run_ast.sh``, which runs
every chunk with the param file the photometry used (``provenance.json`` ``ast_param``: ``dolphot_p2.param`` for
two-pass patches) plus the FakeStars keys. Positions are uniform over the patch core (owner rule), so no ownership cut is
needed later. Recovered = output mag_I < 90 and |dpos| <= 3 px (scripts/ast_tools.read_fake).
"""
from __future__ import annotations

import json
import os
import re

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

FAKE_PARAMS = ["FakeMatch = 3", "FakePSF = 1.5", "FakeStarPSF = 1", "RandomFake = 1", "FakePad = 0"]
DEFAULTS = dict(patches=None, n_patches=3, nfake=10000, chunk=1000, imag=(20.0, 28.5), colour=(-0.5, 1.5), seed=1,
                min_region_frac=0.5, keep_frames=True)


def ast_patches(cfg, patches=None):
    """Names of the AST patches (explicit list or farthest-point sample of the layout)."""
    a = {**DEFAULTS, **cfg.ast}
    if a["patches"]:
        return list(a["patches"])
    p = patches if patches is not None else pd.read_csv(cfg.patches_csv)
    if "region_frac" in p and len(p):
        full = p[p.region_frac >= p.region_frac.max() * a["min_region_frac"]]
        p = full if len(full) else p
    p = p.sort_values("r_deg").reset_index(drop=True)
    if not len(p):
        return []
    c = SkyCoord(p.ra.values, p.dec.values, unit="deg")
    chosen = [0]
    dmin = c.separation(c[0]).deg
    while len(chosen) < min(int(a["n_patches"]), len(p)):
        j = int(np.argmax(dmin))
        chosen.append(j)
        dmin = np.minimum(dmin, c.separation(c[j]).deg)
    return p.name.values[chosen].tolist()


def phot_filters(adir, name):
    desc = open(f"{adir}/{name}.phot.columns").read()
    return re.findall(r"Instrumental (?:AB|VEGA)MAG magnitude, (\S+)$", desc, re.M)


def make_list(cfg, adir, name, n, seed=1, imag=(20.0, 28.5), colour=(-0.5, 1.5), chunk=1000, prefix="fake_in"):
    """Uniform positions over the patch core; I_E uniform in ``imag``, I_E - NISP uniform in ``colour``. Writes
    <prefix>_<k>.txt and <prefix>_all.csv in ``adir``; returns the number of chunks."""
    from .patches import owner
    pat = pd.read_csv(cfg.patches_csv)
    mq = pd.read_csv(cfg.mosaics_csv)
    tiles = SkyCoord(mq.ra.values, mq.dec.values, unit="deg")
    r = pat[pat.name == name].iloc[0]
    g = np.random.default_rng(seed)
    h = fits.getheader(f"{adir}/ref_vis.fits")
    w, X, Y = WCS(h), h["NAXIS1"], h["NAXIS2"]
    xs, ys, got = [], [], 0
    while got < n:
        x, y = np.round(g.uniform(1, X - 1, 4 * n), 2), np.round(g.uniform(1, Y - 1, 4 * n), 2)
        ra, dec = w.pixel_to_world_values(x - 0.5, y - 0.5)
        k, _, _, ix, iy = owner(SkyCoord(ra, dec, unit="deg"), tiles)
        ok = (mq.tile_index.values[k] == r.tile) & (ix == r.ix) & (iy == r.iy)
        xs.append(x[ok])
        ys.append(y[ok])
        got += int(ok.sum())
    x, y = np.concatenate(xs)[:n], np.concatenate(ys)[:n]
    mi, col = g.uniform(*imag, n), g.uniform(*colour, n)
    nisp = [f for f in phot_filters(adir, name) if f.startswith("NISP_")]
    df = pd.DataFrame(dict(in_x=x, in_y=y, in_mag_I=np.round(mi, 3)))
    for f in nisp:
        df[f"in_mag_{f[-1]}"] = np.round(mi - col, 3)
    cols = [f"in_mag_{f[-1]}" for f in nisp] + ["in_mag_I"]        # NISP first, then VIS
    nchunk = max(1, int(np.ceil(n / chunk)))
    for k, part in enumerate(np.array_split(np.arange(n), nchunk)):
        with open(f"{adir}/{prefix}_{k:03d}.txt", "w") as fo:
            for i in part:
                fo.write(f"0 1 {x[i]:.2f} {y[i]:.2f} " + " ".join(f"{df[c].values[i]:.3f}" for c in cols) + "\n")
    df.to_csv(f"{adir}/{prefix}_all.csv", index=False)
    return nchunk


def chunk_param(adir, base_param, k, prefix="fake_in", outprefix="fake_out"):
    pf = f"fake_{k:03d}.param"
    base = [l for l in open(f"{adir}/{base_param}").read().splitlines() if not l.startswith("Fake")]
    open(f"{adir}/{pf}", "w").write("\n".join(base + [f"FakeStars = {prefix}_{k:03d}.txt",
                                                       f"FakeOut = {outprefix}_{k:03d}.fake"] + FAKE_PARAMS) + "\n")
    return pf


def setup(cfg, depth=None, names=None, threads=4, log=print):
    """Write fake lists, per-chunk param files and run_ast.sh for the AST patches. Returns {patch: n_chunks}."""
    from .run_patch import PatchRunner
    a = {**DEFAULTS, **cfg.ast}
    R = PatchRunner(cfg, depth)
    names = names or ast_patches(cfg, R.patches)
    out = {}
    for i, n in enumerate(names):
        d = R.pdir(n, "VISJ")
        if not os.path.exists(f"{d}/DONE"):
            log(f"{n}: VISJ not DONE, skipped")
            continue
        prov = json.load(open(f"{d}/provenance.json")) if os.path.exists(f"{d}/provenance.json") else {}
        base = prov.get("ast_param", "dolphot_p2.param" if os.path.exists(f"{d}/dolphot_p2.param") else "dolphot.param")
        base = base.split()[0]
        problems = []
        if not any(f.endswith(".psf.fits") for f in os.listdir(d)):
            problems.append("no <name>.phot.<i>.psf.fits (keep_psf was off or pass 1 was reused): rerun the patch first")
        broken = [f for f in os.listdir(d) if f.endswith(".fits") and os.path.islink(f"{d}/{f}")
                  and not os.path.exists(f"{d}/{f}")]
        if broken:
            problems.append(f"{len(broken)} chip links dangle: run edv restage --patches {n} first")
        nch = make_list(cfg, d, n, a["nfake"], a["seed"] + i, tuple(a["imag"]), tuple(a["colour"]), a["chunk"])
        lines = ["#!/bin/bash", f"# ASTs for {n} (written by edv ast-setup); base param {base}", f"cd {d}", "set -e"]
        for k in range(nch):
            pf = chunk_param(d, base, k)
            lines.append(f"OMP_NUM_THREADS={threads} {cfg.dolphot_bin} {n}.phot -p{pf} > fake_{k:03d}.log 2>&1")
        open(f"{d}/run_ast.sh", "w").write("\n".join(lines) + "\n")
        os.chmod(f"{d}/run_ast.sh", 0o755)
        out[n] = nch
        log(f"{n}: {a['nfake']} fakes in {nch} chunks, base {base} -> {d}/run_ast.sh"
            + ("; WARNING: " + "; ".join(problems) if problems else ""))
    return out
