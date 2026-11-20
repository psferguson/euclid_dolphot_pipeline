"""Depth and fraction-detected (fracdet) maps.  PARTLY IMPLEMENTED; see the TODO list at the end.

Definitions
  fracdet : fraction of each map pixel covered by usable data. Planned definition: covered by >= 1 VIS chip of the
            pass (from the stage-A ``<frame>.chips.json`` corner polygons) AND inside a patch core that finished
            (DONE marker) -- patch-core membership uses patches.owner(), so every position is counted once.
  depth   : 5-sigma point-source limiting magnitude per pixel from the DOLPHOT magnitude errors: in each pixel, bin the
            catalogue stars by magnitude, take the median ``err_<b>`` per bin and find the magnitude at which the
            median error reaches 1.0857/5 = 0.217 mag (S/N = 5), by interpolation. (DOLPHOT's formal errors may be
            underestimated in crowded or noise-correlated data; calibrate against artificial stars before using the
            absolute numbers.)
Implemented here: a flat-tangent-grid version of both, and the 5-sigma magnitude from an error-vs-magnitude relation.
Not implemented: HEALPix maps (need healpy), artificial-star completeness, per-band joint depth.
"""
from __future__ import annotations

import glob
import json
import os

import numpy as np
import pandas as pd
from matplotlib.path import Path

SNR_ERR = 1.0857   # sigma_mag = 1.0857 / (S/N)


def maglim_from_errors(mag, err, snr=5.0, bins=None, min_per_bin=10):
    """Magnitude where the median DOLPHOT error reaches 1.0857/snr (default 5 sigma).

    mag, err : arrays of the stars used (99/NaN entries are ignored). Returns NaN if the error never reaches the
    target within the sampled range or there are too few stars."""
    mag, err = np.asarray(mag, float), np.asarray(err, float)
    ok = np.isfinite(mag) & np.isfinite(err) & (mag < 90) & (err > 0)
    mag, err = mag[ok], err[ok]
    if len(mag) < 3 * min_per_bin:
        return np.nan
    if bins is None:
        bins = np.arange(np.floor(mag.min()), np.ceil(mag.max()) + 0.25, 0.25)
    idx = np.digitize(mag, bins) - 1
    mc, me = [], []
    for i in range(len(bins) - 1):
        s = idx == i
        if s.sum() >= min_per_bin:
            mc.append(np.median(mag[s]))
            me.append(np.median(err[s]))
    if len(mc) < 2:
        return np.nan
    mc, me = np.array(mc), np.maximum.accumulate(np.array(me))   # error grows with magnitude; enforce monotonic
    target = SNR_ERR / snr
    if me[-1] < target or me[0] > target:
        return np.nan
    return float(np.interp(target, me, mc))


def chip_polygons(cfg, filter_names=("VIS",), observations=None):
    """Corner polygons (RA, Dec of 4 corners) of every chip in the pool (``chips.json`` markers) for the frames whose
    filter is in ``filter_names`` (and observation in ``observations``)."""
    from .frames import load_frames
    fr = load_frames(cfg)
    fr = fr[fr.filter_name.isin(filter_names)]
    if observations is not None:
        fr = fr[fr.observation_id.isin(observations)]
    polys = []
    for f in fr.file_name:
        m = f"{cfg.chips_dir}/{f.replace('.fits', '.chips.json')}"
        if os.path.exists(m):
            polys += [np.c_[c["ra"], c["dec"]] for c in json.load(open(m))]
    return polys


def fracdet_grid(polys, ra0, dec0, half_deg, pix_arcmin=1.0, sub=4):
    """Fraction of each grid pixel covered by >= 1 polygon, on a tangent-plane grid of +-half_deg about (ra0, dec0).

    Each pixel is sampled with sub x sub points. Returns (fracdet[ny, nx], extent) with extent = (xmin, xmax, ymin,
    ymax) in tangent-plane degrees (x increasing to the east). ``polys`` are lists of (ra, dec) vertices."""
    from astropy.coordinates import SkyCoord
    n = int(round(2 * half_deg * 60 / pix_arcmin))
    edges = np.linspace(-half_deg, half_deg, n + 1)
    fine = (edges[:-1, None] + (np.arange(sub) + 0.5)[None, :] * (edges[1] - edges[0]) / sub).ravel()
    gx, gy = np.meshgrid(fine, fine)
    pts = np.c_[gx.ravel(), gy.ravel()]
    fr = SkyCoord(ra0, dec0, unit="deg").skyoffset_frame()
    covered = np.zeros(len(pts), bool)
    for v in polys:
        o = SkyCoord(v[:, 0], v[:, 1], unit="deg").transform_to(fr)
        xy = np.c_[o.lon.wrap_at("180d").deg, o.lat.deg]
        lo, hi = xy.min(0) - 1e-6, xy.max(0) + 1e-6
        near = (pts[:, 0] >= lo[0]) & (pts[:, 0] <= hi[0]) & (pts[:, 1] >= lo[1]) & (pts[:, 1] <= hi[1])
        if near.any():
            covered[near] |= Path(xy).contains_points(pts[near])
    cov = covered.reshape(n * sub, n * sub)
    f = cov.reshape(n, sub, n, sub).mean(axis=(1, 3))
    return f, (-half_deg, half_deg, -half_deg, half_deg)


def depth_grid(cat, band, ra0, dec0, half_deg, cell_arcmin=5.0, snr=5.0, min_stars=60, star_col="star_paper"):
    """5-sigma depth per tangent-plane cell from catalogue stars (``star_col`` True) and ``err_<band>``.
    Returns (depth[ny, nx], extent); NaN where a cell has too few stars or the limit is not reached."""
    from astropy.coordinates import SkyCoord
    o = SkyCoord(cat.ra.values, cat.dec.values, unit="deg").transform_to(SkyCoord(ra0, dec0, unit="deg").skyoffset_frame())
    x, y = o.lon.wrap_at("180d").deg, o.lat.deg
    n = int(round(2 * half_deg * 60 / cell_arcmin))
    edges = np.linspace(-half_deg, half_deg, n + 1)
    ix, iy = np.digitize(x, edges) - 1, np.digitize(y, edges) - 1
    sel = (cat[star_col].values if star_col else np.ones(len(cat), bool)) & (ix >= 0) & (ix < n) & (iy >= 0) & (iy < n)
    mag, err = cat[f"mag_{band}"].values, cat[f"err_{band}"].values
    out = np.full((n, n), np.nan)
    df = pd.DataFrame(dict(ix=ix[sel], iy=iy[sel], m=mag[sel], e=err[sel]))
    for (i, j), g in df.groupby(["iy", "ix"]):
        if len(g) >= min_stars:
            out[i, j] = maglim_from_errors(g.m, g.e, snr)
    return out, (-half_deg, half_deg, -half_deg, half_deg)


def healpix_maps(*args, **kwargs):
    """TODO: HEALPix (nside 512/1024/4096, RING or NEST) versions of fracdet and 5-sigma depth, for comparison with
    the all-sky MER-catalogue maps. Needs healpy (patch-core polygons -> hp.query_polygon with inclusive=False and
    subpixel supersampling for the fraction)."""
    raise NotImplementedError("healpix depth/fracdet maps are not implemented yet (see module docstring)")


def artificial_star_depth(*args, **kwargs):
    """TODO: absolute depth from DOLPHOT artificial stars (``fakelist`` + the ``FakeStars`` parameter of dolphot)
    injected per patch; recovered fraction vs magnitude gives the 50 % / 90 % completeness depth, and calibrates the
    formal-error depth above."""
    raise NotImplementedError("artificial-star depth is not implemented yet (see module docstring)")
