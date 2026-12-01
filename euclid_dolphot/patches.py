"""Patch layout. Each MER tile has a 30' x 30' core; a core is split into 4 x 4 patches of 7.5'.

OWNERSHIP RULE (owner()): a sky position belongs to the MER tile in whose tangent-plane (sky-offset) frame it is most
central, i.e. the tile with the smallest Chebyshev offset max(|dx|, |dy|). Adjacent MER tiles overlap, so every position
has exactly one owner, and the merge keeps a star only in its owning patch. The same function lays out the patches and
cleans the merged catalogue.

Region types (config ``region:``)
  disk : all points within radius_deg of the field centre (``n_sample`` random points, ``seed``); with
         ``require_vis_coverage: true`` only points inside a VIS frame footprint count, so patches with no VIS data are
         not created.
  box  : an RA/Dec box [ra0, ra1] x [dec0, dec1] sampled on a ``grid`` x ``grid`` grid; ``region_frac`` in the output
         is the fraction of grid points owned by each patch.
  strip, polygon : great-circle strip or sky polygon (region.py), sampled on a ``step_arcmin`` grid; ``region_frac`` as
         for a box; ``require_vis_coverage`` as for a disk.
Output (``paths.patches_csv``): one row per patch, sorted by distance from the field centre (the queue runs nearest
first), with name ``t<tile>_<ix><iy>``.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord
from matplotlib.path import Path

from .frames import build_mosaics_csv, parse_stc

P = 7.5          # patch size [arcmin] (fixed by the 4x4 split of the 30' MER tile core)
TILE_HALF = 15.0  # half size of the tile core [arcmin]


def tile_offsets(pts, tiles):
    """(n_pts, n_tiles) arrays of offsets [arcmin] in each tile's sky-offset frame."""
    dx = np.empty((len(pts), len(tiles)))
    dy = np.empty_like(dx)
    for k in range(len(tiles)):
        o = pts.transform_to(tiles[k].skyoffset_frame())
        dx[:, k] = o.lon.arcmin
        dy[:, k] = o.lat.arcmin
    return dx, dy


def owner(pts, tiles):
    """Index of the owning tile, (x, y) offsets in its frame [arcmin], and the patch indices (ix, iy) in 0..3."""
    dx, dy = tile_offsets(pts, tiles)
    k = np.argmin(np.maximum(np.abs(dx), np.abs(dy)), axis=1)
    i = np.arange(len(pts))
    x, y = dx[i, k], dy[i, k]
    return k, x, y, np.clip(np.floor((x + TILE_HALF) / P), 0, 3).astype(int), \
        np.clip(np.floor((y + TILE_HALF) / P), 0, 3).astype(int)


def load_mosaics(cfg):
    """Tile table (file_name, tile_index, ra, dec). Built from the mosaic directory headers if the CSV is absent."""
    import os
    from .frames import filter_tiling
    m = pd.read_csv(cfg.mosaics_csv) if os.path.exists(cfg.mosaics_csv) else build_mosaics_csv(cfg.mosaic_dir, cfg.mosaics_csv)
    return filter_tiling(m, cfg.mosaic_tiling)      # wide tiling only (NotImplementedError for deep)


def _sample_region(cfg, frames=None):
    C0 = cfg.centre
    rg = cfg.region
    if rg["kind"] == "disk":
        g = np.random.default_rng(rg.get("seed", 1))
        n = int(rg.get("n_sample", 200000))
        pts = C0.directional_offset_by(2 * np.pi * g.random(n) * u.rad, np.sqrt(g.random(n)) * rg["radius_deg"] * u.deg)
        cov = np.ones(n, bool)
        if rg.get("require_vis_coverage"):
            fr = C0.skyoffset_frame()
            o = pts.transform_to(fr)
            px, py = o.lon.deg, o.lat.deg
            cov = np.zeros(n, bool)
            for s in frames[frames.instrument_name == "VIS"].stc_s:
                v = parse_stc(s)
                ov = SkyCoord(v[:, 0], v[:, 1], unit="deg").transform_to(fr)
                cov |= Path(np.c_[ov.lon.deg, ov.lat.deg]).contains_points(np.c_[px, py])
        return pts, cov
    if rg["kind"] == "box":
        ra0, ra1 = rg["ra"]
        de0, de1 = rg["dec"]
        gra, gde = np.meshgrid(np.linspace(ra0, ra1, rg.get("grid", 300)), np.linspace(de0, de1, rg.get("grid", 300)))
        return SkyCoord(gra.ravel(), gde.ravel(), unit="deg"), np.ones(gra.size, bool)
    if rg["kind"] in ("strip", "polygon"):
        from .region import make_region
        ra, dec, cov = make_region(cfg).sample(frames)
        return SkyCoord(ra, dec, unit="deg"), cov
    raise ValueError(f"unknown region kind {rg['kind']!r}")


def build_layout(cfg, frames=None, verbose=True, mosaics=None):
    """Return the patch table (DataFrame). ``frames`` (from frames.load_frames) is needed only for
    ``require_vis_coverage``; ``mosaics`` = tile table in memory (default: the mosaics csv)."""
    C0 = cfg.centre
    from .frames import filter_tiling
    m = (filter_tiling(mosaics, cfg.mosaic_tiling) if mosaics is not None else load_mosaics(cfg)).reset_index(drop=True)
    tc = SkyCoord(m.ra.values, m.dec.values, unit="deg")
    pts, cov = _sample_region(cfg, frames)
    k, x, y, ix, iy = owner(pts, tc)
    if verbose:
        print("max |offset| in owning tile frame [arcmin]:", np.abs(x).max().round(2), np.abs(y).max().round(2))
    box = cfg.region["kind"] in ("box", "strip", "polygon")
    rows = []
    for kk, a, b in sorted(set(zip(k[cov], ix[cov], iy[cov]))):
        cen = SkyCoord(lon=(-TILE_HALF + P * (a + .5)) * u.arcmin, lat=(-TILE_HALF + P * (b + .5)) * u.arcmin,
                       frame=tc[kk].skyoffset_frame()).icrs
        row = dict(tile=int(m.tile_index[kk]), ix=int(a), iy=int(b), ra=cen.ra.deg, dec=cen.dec.deg,
                   mosaic=m.file_name[kk])
        if cfg.mosaic_key_template:
            row["mosaic_key"] = cfg.mosaic_key_template.format(tile=int(m.tile_index[kk]), file=m.file_name[kk])
        row.update(tile_ra=m.ra[kk], tile_dec=m.dec[kk])
        if box:
            row["region_frac"] = float(np.mean((k == kk) & (ix == a) & (iy == b)))
        rows.append(row)
    p = pd.DataFrame(rows)
    p["r_deg"] = SkyCoord(p.ra, p.dec, unit="deg").separation(C0).deg
    p = p.sort_values("r_deg").reset_index(drop=True)
    p["name"] = [f"t{t}_{a}{b}" for t, a, b in zip(p.tile, p.ix, p.iy)]
    if verbose:
        print(len(p), "patches,", p.tile.nunique(), "tiles; sampled points not covered:", round(1 - cov.mean(), 4))
    return p


def write_layout(cfg, out=None):
    """Build and write the patch table (default ``paths.patches_csv``)."""
    from .frames import load_frames
    need = cfg.region.get("require_vis_coverage")
    p = build_layout(cfg, load_frames(cfg) if need else None)
    p.to_csv(out or cfg.patches_csv, index=False)
    return p
