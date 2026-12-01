"""Merge the DOLPHOT patches of one depth into one catalogue (parallel over patches).

Per patch (worker):
  * read <name>.phot (global columns + per-filter VIS_I / NISP_J columns); ra/dec from the patch ref_vis.fits WCS
  * keep only stars in the patch's own core: patches.owner() must give this patch's (tile, ix, iy), so every sky
    position is kept exactly once and the margins are dropped
  * star/galaxy flags from starcut.classify ("paper" and "strict")
  * H band from the forced run in patches_H/<name> (row-aligned with the VIS+J .phot; checked on x, y)
  * MER match (0.2") from the MER catalogue (parquet, or the FINAL-CAT FITS tables of the field's tiles)
  * ring-excess inputs (ring.py) on the patch's MER BGSUB VIS mosaic, for star_paper stars with I < 90. If
    ``merge.noise_match_sigma`` is set and the mosaic's robust pixel sigma is lower, Gaussian noise is added to the
    cutout to reach that sigma (used to degrade the DEEP GOODS-S mosaics to the Eri VI wide-survey noise; seeded per
    patch name so the result is reproducible)
After all patches: fpsf is fitted once over the catalogue, ring_excess/on_galaxy are computed, SFD E(B-V) and dereddened
magnitudes are added, and a zstd-compatible parquet with metadata is written.
Mags are DOLPHOT AB (VIS is labelled VEGAMAG by DOLPHOT but is AB), not dereddened; 99 = not measured.
Patches without a DONE marker are skipped and listed in the metadata ("missing_patches").
"""
from __future__ import annotations

import glob
import json
import os
import re
import time
import warnings
import zlib
from multiprocessing import Pool

import numpy as np
import pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.wcs import WCS

from . import ring, sfd, starcut
from .patches import owner

warnings.simplefilter("ignore")

MER_COLS = ["RIGHT_ASCENSION", "DECLINATION", "OBJECT_ID", "POINT_LIKE_PROB", "SPURIOUS_FLAG", "SEGMENTATION_AREA",
            "FLUX_VIS_TO_H_TEMPLFIT", "FLUX_Y_TEMPLFIT", "FLUX_J_TEMPLFIT", "FLUX_H_TEMPLFIT", "GAL_EBV"]
FILTERS = [("VIS_I", "I"), ("NISP_Y", "Y"), ("NISP_J", "J"), ("NISP_H", "H")]
PERF = [("err", "Magnitude uncertainty"), ("snr", "Signal-to-noise"), ("sharp", "Sharpness"), ("round", "Roundness"),
        ("crowd", "Crowding"), ("chi", "Chi"), ("sky", "Total sky level"), ("flag", "Photometry quality flag")]
TYPE = "Object type (1=bright star, 2=faint, 3=elongated, 4=hot pixel, 5=extended)"
MATCH_RADIUS = 0.2     # arcsec, MER match

_CTX = {}   # shared with forked workers (copy-on-write): cfg, depth work dir, patches, tiles, MER


def read_phot(pdir, name):
    desc = [re.sub(r"^\d+\.\s*", "", c) for c in open(f"{pdir}/{name}.phot.columns").read().splitlines()]
    ncol = next(i for i, d in enumerate(desc) if "EUC_" in d)
    ph = pd.read_csv(f"{pdir}/{name}.phot", sep=r"\s+", header=None, usecols=range(ncol), dtype=np.float64,
                     engine="c").to_numpy()
    return ph, desc[:ncol]


def load_mer(cfg):
    """MER catalogue as a DataFrame with MER_COLS.

    Source: ``mer.parquet`` if set, else ``mer.fits_glob`` (hdu 1 of each FINAL-CAT file; the files of all tiles of the
    field, see ``edv fetch --mer``). FITS files are memory-mapped and only the MER_COLS columns are read (a FINAL
    catalogue has ~470 columns and ~180 MB); rows farther than ``rmax_deg + 0.3`` deg from the field centre are dropped
    (the merge only looks 0.25 deg around each patch); duplicate OBJECT_IDs (tile overlaps) are dropped."""
    if cfg.mer.get("parquet"):
        return pd.read_parquet(cfg.mer["parquet"], columns=MER_COLS)
    if cfg.mer.get("fits_glob"):
        files = sorted(glob.glob(cfg.mer["fits_glob"]))
        if not files:
            raise FileNotFoundError(cfg.mer["fits_glob"])
        if os.path.exists(cfg.mer_keys_csv):
            want = pd.read_csv(cfg.mer_keys_csv).dropna(subset=["key"]).key.map(os.path.basename)
            miss = sorted(set(want) - {os.path.basename(f) for f in files})
            if miss:
                print(f"WARNING: {len(miss)} MER catalogues listed in {cfg.mer_keys_csv} are not downloaded: {miss[:3]}...",
                      flush=True)
        lim, parts = cfg.rmax_deg + 0.3, []
        for f in files:
            with fits.open(f, memmap=True) as h:
                d = h[1].data
                ra, de = np.asarray(d["RIGHT_ASCENSION"], float), np.asarray(d["DECLINATION"], float)
                near = SkyCoord(ra, de, unit="deg").separation(cfg.centre).deg < lim
                parts.append(pd.DataFrame({c: np.asarray(d[c])[near].astype(float if c != "OBJECT_ID" else np.int64)
                                           for c in MER_COLS}))
        mer = pd.concat(parts, ignore_index=True)
        return mer.drop_duplicates("OBJECT_ID").reset_index(drop=True)
    raise ValueError("config mer: needs 'parquet' or 'fits_glob'")


def ring_stamps(cfg, r, name, c, todo):
    """Ring/core photometry on the patch's MER VIS mosaic for the rows ``todo`` of the owned catalogue (positions ``c``).
    Returns (ring_med, core_flux, sig_ring) arrays (NaN where not computed)."""
    n = len(c)
    with fits.open(f"{cfg.mosaic_dir}/{r.mosaic}", memmap=True) as hl:
        cut = Cutout2D(hl[0].data, SkyCoord(r.ra, r.dec, unit="deg"), (7.5 * 60 + 20) * u.arcsec,
                       wcs=WCS(hl[0].header), mode="partial", fill_value=np.nan)
    img = cut.data.astype("f8")
    good = np.isfinite(img) & (img != 0)
    noise = ring.robust_sigma(img, good)
    target = cfg.merge.get("noise_match_sigma")
    if target and noise < target:   # degrade to the target depth
        rng = np.random.default_rng(zlib.crc32(name.encode()))
        img = img + rng.normal(0, np.sqrt(target ** 2 - noise ** 2), img.shape)
        noise = ring.robust_sigma(img, good)
    px, py = cut.wcs.world_to_pixel(c[todo])
    ringmed = np.full(n, np.nan)
    coref = np.full(n, np.nan)
    ringmed[todo], coref[todo] = ring.ring_core(img, px, py)
    return ringmed, coref, ring.sig_ring(noise)


def precompute_ring(cfg, depth, name):
    """Compute and save <patch dir>/<name>.ring.npz (ring/core stamps from the MER mosaic) right after a patch has
    finished, so the mosaic can be deleted before the merge (``stream.delete_mosaics``). The merge uses the file if present."""
    patches = pd.read_csv(cfg.patches_csv)
    mq = pd.read_csv(cfg.mosaics_csv)
    _CTX.update(cfg=cfg, W=depth.work_dir, patches=patches, mq=mq, tiles=SkyCoord(mq.ra.values, mq.dec.values, unit="deg"),
                mer=None)
    _, df, c, r, todo = do_patch(name, with_mer=False, with_ring=False)
    rm, cf, sg = ring_stamps(cfg, r, name, c, todo)
    np.savez(f"{depth.work_dir}/patches/{name}/{name}.ring.npz", ring_med=rm, core_flux=cf, sig_ring=sg, todo=todo)


def do_patch(name, with_mer=True, with_ring=True):
    cfg, W, PATCHES, TILES, MQ, MER = (_CTX[k] for k in ("cfg", "W", "patches", "tiles", "mq", "mer"))
    C0 = cfg.centre
    t0 = time.time()
    r = PATCHES[PATCHES.name == name].iloc[0]
    pdir = f"{W}/patches/{name}"
    ph, desc = read_phot(pdir, name)
    col = lambda n: ph[:, desc.index(n)]
    w = WCS(fits.getheader(f"{pdir}/ref_vis.fits"))
    ra, dec = w.pixel_to_world_values(ph[:, 2] - 0.5, ph[:, 3] - 0.5)
    c = SkyCoord(ra, dec, unit="deg")
    k, _, _, ix, iy = owner(c, TILES)
    own = (MQ.tile_index.values[k] == r.tile) & (ix == r.ix) & (iy == r.iy)
    n_all = len(ph)
    ph_all_xy = ph[:, 2:4].copy()
    ph, ra, dec, c = ph[own], ra[own], dec[own], c[own]

    df = pd.DataFrame(dict(patch=name, ra=ra, dec=dec, x=ph[:, 2], y=ph[:, 3],
                           r_deg=c.separation(C0).deg,
                           chi=col("Chi for fit"), snr=col("Signal-to-noise"), sharp=col("Object sharpness"),
                           round=col("Object roundness"), crowd=col("Crowding"), type=col(TYPE).astype(np.int8)))
    for f, b in FILTERS:
        mc = [d for d in desc if re.match(rf"Instrumental (AB|VEGA)MAG magnitude, {f}$", d)]
        if not mc:
            continue
        df[f"mag_{b}"] = col(mc[0]).astype(np.float32)
        for kk, n in PERF:
            df[f"{kk}_{b}"] = col(f"{n}, {f}").astype(np.int8 if kk == "flag" else np.float32)
    # forced roles: warm-start runs in patches_H/<name> (role H) or patches_<role>/<name>, filters from cfg.bands[role]
    # (H: NIR_H by default, NIR_J when bands = {VISJ: [VIS, NIR_H], H: [NIR_J]}), same star order as the joint .phot
    from .run_patch import role_dir
    for role in cfg.forced_roles:
        hdir = f"{W}/{role_dir(role)}/{name}"
        if not os.path.exists(f"{hdir}/DONE"):
            continue
        hp, hdesc = read_phot(hdir, name)
        if len(hp) != n_all or not np.array_equal(hp[:, 2:4], np.r_[ph_all_xy]):
            raise RuntimeError(f"{name}: forced-run ({role}) rows do not line up with the joint-run rows")
        hp = hp[own]
        hcol = lambda n, hp=hp, hdesc=hdesc: hp[:, hdesc.index(n)]
        for f, b in FILTERS:
            mc = [d for d in hdesc if re.match(rf"Instrumental (AB|VEGA)MAG magnitude, {f}$", d)]
            if not mc or f"mag_{b}" in df:
                continue
            df[f"mag_{b}"] = hcol(mc[0]).astype(np.float32)
            for kk, n in PERF:
                df[f"{kk}_{b}"] = hcol(f"{n}, {f}").astype(np.int8 if kk == "flag" else np.float32)
    # photometry pass of this patch (2 = two-pass, 1 = single pass or a two-pass patch that fell back to single pass)
    prov = f"{pdir}/provenance.json"
    pinfo = json.load(open(prov)) if os.path.exists(prov) else {}
    df["pass"] = np.int8(pinfo.get("pass") or (2 if cfg.two_pass.get("enabled") else 1))
    sp, gal = starcut.classify(col, "paper")
    ss, _ = starcut.classify(col, "strict")
    df["star_paper"], df["star_strict"], df["galaxy"] = sp, ss, gal

    if with_mer:
        # MER subset around the patch, then 0.2" match
        pad = 0.25
        sel = (np.abs(MER["DECLINATION"] - r.dec) < pad) & \
              (np.abs(((MER["RIGHT_ASCENSION"] - r.ra + 180) % 360) - 180) * np.cos(np.radians(r.dec)) < pad)
        m = MER[sel].reset_index(drop=True)
        mcrd = SkyCoord(m.RIGHT_ASCENSION.values, m.DECLINATION.values, unit="deg")
        idx, sep, _ = c.match_to_catalog_sky(mcrd)
        ok = sep.arcsec < MATCH_RADIUS
        df["mer_object_id"] = np.where(ok, m.OBJECT_ID.values[idx], 0).astype(np.int64)
        df["mer_sep_arcsec"] = np.where(ok, sep.arcsec, np.nan)
        for kk, n in [("POINT_LIKE_PROB", "mer_point_like_prob"), ("SPURIOUS_FLAG", "mer_spurious_flag"),
                      ("SEGMENTATION_AREA", "mer_segmentation_area")]:
            df[n] = np.where(ok, m[kk].values.astype(float)[idx], np.nan)
        for b, src in [("I", "FLUX_VIS_TO_H_TEMPLFIT"), ("Y", "FLUX_Y_TEMPLFIT"), ("J", "FLUX_J_TEMPLFIT"),
                       ("H", "FLUX_H_TEMPLFIT")]:
            fl = m[src].values.astype(float)[idx]
            df[f"mer_mag_{b}_templfit"] = np.where(ok & (fl > 0), -2.5 * np.log10(np.where(fl > 0, fl, 1)) + 23.9, np.nan)
        df["ebv"] = m.GAL_EBV.values.astype(float)[idx]

    # ring/core photometry on the MER VIS mosaic for paper stars (or the stamps saved by precompute_ring)
    todo = np.where(sp & (df.mag_I.values < 90))[0]
    if not with_ring:
        return name, df, c, r, todo
    npz = f"{pdir}/{name}.ring.npz"
    if os.path.exists(npz):
        z = np.load(npz)
        if len(z["ring_med"]) != len(df) or not np.array_equal(z["todo"], todo):
            raise RuntimeError(f"{name}: {npz} does not match the catalogue")
        df["ring_med"], df["core_flux"], df["sig_ring"] = z["ring_med"], z["core_flux"], z["sig_ring"]
    else:
        df["ring_med"], df["core_flux"], df["sig_ring"] = ring_stamps(cfg, r, name, c, todo)
    return name, df, dict(name=name, n_phot=n_all, n_owned=int(own.sum()), n_paper=int(sp.sum()), n_mer=int(ok.sum()),
                          sec=round(time.time() - t0, 1), **{"pass": int(df["pass"].iloc[0]) if len(df) else None},
                          fallback=pinfo.get("fallback", ""), attempt=pinfo.get("attempt", 0),
                          margin_arcmin=pinfo.get("margin_arcmin"), cpu_core_h=pinfo.get("cpu_core_h"),
                          pass1_cpu_core_h=(pinfo.get("pass1") or {}).get("cpu_core_h"))


def run_merge(cfg, depth=None, nproc=None, out=None):
    depth = cfg.depth(depth)
    nproc = nproc or int(cfg.merge.get("nproc", 16))
    out = out or cfg.out_parquet(depth.name)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    t0 = time.time()
    patches = pd.read_csv(cfg.patches_csv)
    mq = pd.read_csv(cfg.mosaics_csv)
    _CTX.update(cfg=cfg, W=depth.work_dir, patches=patches, mq=mq,
                tiles=SkyCoord(mq.ra.values, mq.dec.values, unit="deg"), mer=load_mer(cfg))
    print(f"MER: {len(_CTX['mer'])} rows ({time.time() - t0:.0f}s)", flush=True)
    done = [n for n in patches.name if os.path.exists(f"{depth.work_dir}/patches/{n}/DONE")]
    missing = [n for n in patches.name if n not in done]
    print(f"{len(done)} patches done, missing: {missing}", flush=True)
    parts, stats = [], []
    with Pool(nproc) as pool:    # fork: workers inherit _CTX
        for i, (name, df, st) in enumerate(pool.imap_unordered(do_patch, done), 1):
            parts.append(df)
            stats.append(st)
            if i % 20 == 0 or i == len(done):
                print(f"  {i}/{len(done)} patches ({time.time() - t0:.0f}s)", flush=True)
    cat = pd.concat(parts, ignore_index=True)
    cat.insert(0, "id", np.arange(len(cat), dtype=np.int64))

    fpsf = ring.apply_veto(cat)
    sfd.deredden(cat, sfd.ebv_sfd(cat.ra.values, cat.dec.values, cfg.sfd))
    print(f"SFD E(B-V): median {np.median(cat.ebv_sfd):.4f}, range {cat.ebv_sfd.min():.4f}-{cat.ebv_sfd.max():.4f}")
    sci_meta = {}
    if cfg.science.get("enabled", True):
        from . import science
        sci_meta = science.add_columns(cat, cfg.science)

    pd.DataFrame(stats).sort_values("name").to_csv(out.replace(".parquet", "_patch_stats.csv"), index=False)
    C0 = cfg.centre
    meta = {"source": f"{depth.work_dir}/patches/*/<name>.phot (core-owned rows only, patches.owner)",
            "field": cfg.name, "depth": depth.name, "observations": ",".join(map(str, depth.observations or [])),
            "centre_ra": C0.ra.deg, "centre_dec": C0.dec.deg, "missing_patches": ",".join(missing),
            "noise_match_sigma": str(cfg.merge.get("noise_match_sigma")),
            "star_paper": starcut.describe("paper"), "star_strict": starcut.describe("strict"),
            "galaxy": "type 3/5 or sharp_VIS < -0.3, VIS S/N >= 5",
            "on_galaxy": f"ring_excess > {ring.VETO_TH}; ring/core PSF fraction {fpsf:.3e}; only computed for star_paper rows",
            "mags": "mag_*: AB, not dereddened; 99 = no measurement", "mer_object_id": "0 = no MER match within 0.2 arcsec",
            "ebv_sfd": "SFD98 E(B-V) at the source (raw SFD scale, nside-2048 map)",
            "mag0": "mag0_* = mag_* - R * ebv_sfd with R = " + str(sfd.R_EXT) + "; 99 = no measurement",
            "ebv": "MER GAL_EBV of the matched/nearest MER source (different scale; prefer ebv_sfd)",
            "bands": f"joint fit: {cfg.bands['VISJ']}; forced warm-start runs at the joint-fit positions: "
                     + "; ".join(f"{r}: {cfg.bands[r]}" for r in cfg.forced_roles),
            "pass": "2 = two-pass photometry, 1 = single pass (or a two-pass patch that fell back to single pass, see "
                    "_patch_stats.csv fallback)",
            "gave_up_patches": ",".join(sorted(n for n in patches.name if os.path.exists(f"{depth.work_dir}/patches/{n}/GAVEUP"))),
            **sci_meta}
    import pyarrow as pa
    import pyarrow.parquet as pq
    tab = pa.Table.from_pandas(cat, preserve_index=False)
    tab = tab.replace_schema_metadata({**(tab.schema.metadata or {}), **{k.encode(): str(v).encode() for k, v in meta.items()}})
    pq.write_table(tab, out)
    print(f"wrote {out}: {len(cat)} rows, {len(cat.columns)} cols; star_paper {int(cat.star_paper.sum())}, "
          f"star_strict {int(cat.star_strict.sum())}, galaxy {int(cat.galaxy.sum())}, on_galaxy {int(cat.on_galaxy.sum())}, "
          f"MER matched {int((cat.mer_object_id != 0).sum())}; {time.time() - t0:.0f}s")
    return cat
