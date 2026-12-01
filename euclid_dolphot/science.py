"""Science columns added to every merged catalogue (``science.enabled``, default true), or to an existing parquet with
``edv science IN OUT``. Port of the project scripts that produced the distributed catalogues:
scripts/star_classifiers.py, add_star_columns(_2pass).py, prep_drive_catalog.py, add_total_mags.py.

star_complete  DOLPHOT-only 'complete' star classifier fitted on GOODS-S with HST truth (data/classifier_fit_{1,2}pass.json,
               copies of results/goodss/validation{,_2pass}/classifier_fit.json):
                 star_paper & snr_I >= SNRMIN & |sharp_I - (MU0 + MU1/snr_I)| <= K * hypot(S0, S1/snr_I)
                 & |round_I| < ROUND & crowd_I < CROWD & chi_I < CHI & flag_I <= FLAG (if FLAG < 99) & ~on_galaxy
               Two-pass rows (pass == 2) use the two-pass fit with its fixed locus (MU0 = 0.0035; the two-pass per-patch
               sharp zero point is stable to a few mmag). Single-pass rows (pass == 1: single-pass runs and two-pass
               patches that fell back) use the single-pass fit with MU0 replaced per patch by ``sharp_zp``
               (``recentre_single_pass``, default true): the single-pass locus moves from patch to patch (GOODS-S 0.085;
               Fornax 7 -0.00..0.15; Eri V 0.05..0.15; Ret II core ~0.01 vs ~0.06 outside), and the fixed window kept 34 %
               of likely Ret II members against 75 % recentred.
sharp_zp       per-patch median sharp_I of bright MER-confirmed stars (19 < I < 23.5, MER point_like_prob > 0.9,
               star_paper); patches with fewer than ``sharp_zp_min_stars`` (15) such stars get the median over patches.
               Written for every row (two-pass rows: the fixed MU0 used). ``sharp_zp_nstar`` = stars used (0 = filled).
stars_v        star_complete & ~(matched to MER within 0.2" & mer_point_like_prob <= ``mer_veto_plp`` (0.05)): the
               MER point-like veto; unmatched sources are kept.
star_complete_plp / stars_v_plp   ... | (matched to MER & mer_point_like_prob > ``mer_add_plp`` (0.25)).
magtot_b, mag0tot_b   total-flux AB magnitudes = mag_b (mag0_b) + delta_b (99 stays 99), delta from
               data/eecorr_best.json (copy of results/eecorr/eecorr_best.json): I -0.020 (VIS zero point vs Gaia XP
               synthetic I_E), J -0.050, H -0.068 (DOLPHOT's 1.3"/1.13" aperture -> total, curves of growth).
               Constant per band, so they change no selection. Bands without a measured correction (Y) get
               magtot_Y = mag0tot_Y = NaN (stated in the metadata).
Recommended science range (eridanus_gc/dolphot_assessment/README.md, rev. 2): 24 < I < 25.5 (I < 25.0 for I-H, forced H
is 51 % detected at I = 25.5); fainter than 25.5 compact galaxies dominate.
"""
from __future__ import annotations

import json
import os

import numpy as np

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
DEFAULTS = dict(recentre_single_pass=True, sharp_zp_min_stars=15, sharp_zp_mag=(19.0, 23.5), sharp_zp_plp=0.9,
                mer_veto_plp=0.05, mer_add_plp=0.25, fit_1pass=None, fit_2pass=None, eecorr=None)
SCIENCE_RANGE = "24 < I < 25.5 (I < 25.0 for colours with forced H)"


def load_json(path):
    return json.load(open(path))


def load_fit(npass, sc=None):
    sc = {**DEFAULTS, **(sc or {})}
    path = sc[f"fit_{npass}pass"] or os.path.join(DATA, f"classifier_fit_{npass}pass.json")
    f = load_json(path)
    return f, {k: f["locus"][k] for k in ("MU0", "MU1", "S0", "S1")}, path


def sharp_locus(snr, locus):
    snr = np.clip(np.asarray(snr, float), 1.0, None)
    return locus["MU0"] + locus["MU1"] / snr, np.hypot(locus["S0"], locus["S1"] / snr)


def classify(df, params, locus):
    """Boolean star selection (star_classifiers.classify). ``locus['MU0']`` may be an array (per-row recentring)."""
    g = lambda c: np.asarray(df[c])
    snr, sh = g("snr_I"), g("sharp_I")
    mu, sig = sharp_locus(snr, locus)
    with np.errstate(invalid="ignore"):
        sel = g("star_paper").astype(bool) & (snr >= params["SNRMIN"]) & (np.abs(sh - mu) <= params["K"] * sig)
        sel &= np.abs(g("round_I")) < params["ROUND"]
        if np.isfinite(params.get("CROWD", np.inf)):
            sel &= g("crowd_I") < params["CROWD"]
        if np.isfinite(params.get("CHI", np.inf)):
            sel &= g("chi_I") < params["CHI"]
        if params.get("FLAG", 99) < 99:
            sel &= g("flag_I") <= params["FLAG"]
    if params.get("VETO", True):
        sel &= ~g("on_galaxy").astype(bool)
    return sel


def sharp_zp(df, sc=None):
    """(per-row sharp_zp, per-row number of stars used) for the rows of ``df`` (grouped by ``patch``)."""
    sc = {**DEFAULTS, **(sc or {})}
    lo, hi = sc["sharp_zp_mag"]
    with np.errstate(invalid="ignore"):
        k = ((df.mag_I > lo) & (df.mag_I < hi) & (df.mer_object_id != 0) & (df.mer_point_like_prob > sc["sharp_zp_plp"])
             & df.star_paper.astype(bool))
    g = df[k].groupby("patch").sharp_I.agg(["median", "size"])
    good = g[g["size"] >= sc["sharp_zp_min_stars"]]
    fill = float(good["median"].median()) if len(good) else float(df.sharp_I[k].median()) if k.any() else np.nan
    zp = df.patch.map(good["median"]).fillna(fill).to_numpy(float)
    n = df.patch.map(good["size"]).fillna(0).to_numpy(int)
    return zp, n


def add_columns(cat, sc=None):
    """Add the science columns to a merged catalogue in place. Returns parquet metadata entries (str -> str)."""
    sc = {**DEFAULTS, **(sc or {})}
    ps = cat["pass"].to_numpy() if "pass" in cat else np.full(len(cat), 1, np.int8)
    comp = np.zeros(len(cat), bool)
    zp = np.full(len(cat), np.nan, np.float32)
    nzp = np.zeros(len(cat), np.int16)
    desc = []
    for p in (1, 2):
        k = ps == p
        if not k.any():
            continue
        f, locus, path = load_fit(p, sc)
        sub = cat[k]
        if p == 1 and sc["recentre_single_pass"]:
            z, n = sharp_zp(sub, sc)
            locus = dict(locus, MU0=z)
            zp[k], nzp[k] = z, n
            npatch = sub.patch.nunique()
            nfill = int(sub.loc[n == 0, "patch"].nunique())
            desc.append(f"pass 1: {os.path.basename(path)} with MU0 -> per-patch sharp_zp (median {np.nanmedian(z):.3f}, "
                        f"range {np.nanmin(z):.3f}..{np.nanmax(z):.3f}; {nfill}/{npatch} patches filled with the median)")
        else:
            zp[k] = locus["MU0"]
            desc.append(f"pass {p}: {os.path.basename(path)} fixed locus MU0={locus['MU0']:.4f}")
        comp[k] = classify(sub, f["complete"], locus)
        pr = f["complete"]
        desc[-1] += (f" MU1={locus['MU1']:.4f} S0={locus['S0']:.4f} S1={locus['S1']:.4f}; K={pr['K']} ROUND={pr['ROUND']} "
                     f"CROWD={pr['CROWD']} CHI={pr['CHI']} FLAG={pr['FLAG']} SNRMIN={pr['SNRMIN']} veto={pr['VETO']}")
    matched = cat.mer_object_id.to_numpy() != 0
    plp = np.nan_to_num(cat.mer_point_like_prob.to_numpy(float), nan=-1)
    sv = comp & ~(matched & ~(plp > sc["mer_veto_plp"]))
    add = matched & (plp > sc["mer_add_plp"])
    cat["sharp_zp"], cat["sharp_zp_nstar"] = zp, nzp
    cat["star_complete"], cat["stars_v"] = comp, sv
    cat["star_complete_plp"], cat["stars_v_plp"] = comp | add, sv | add
    ee_path = sc["eecorr"] or os.path.join(DATA, "eecorr_best.json")
    ee = load_json(ee_path)
    no_ee = []
    for b in "IJHY":
        for base, new in ((f"mag_{b}", f"magtot_{b}"), (f"mag0_{b}", f"mag0tot_{b}")):
            if base not in cat:
                continue
            if b not in ee:              # e.g. Y: no aperture -> total correction measured: NaN, not a guess
                cat[new] = np.full(len(cat), np.nan, np.float32)
                no_ee.append(b)
                continue
            v = cat[base].to_numpy(np.float32)
            cat[new] = np.where(v < 90, v + np.float32(ee[b]["delta"]), v).astype(np.float32)
    print(f"science: star_complete {int(comp.sum())}, stars_v {int(sv.sum())}, star_complete_plp {int((comp | add).sum())}; "
          + " | ".join(desc), flush=True)
    return {
        "star_complete": ("DOLPHOT-only complete classifier: star_paper & snr_I>=SNRMIN & |sharp_I-(MU0+MU1/snr_I)| <= "
                          "K*hypot(S0,S1/snr_I) & |round_I|<ROUND & crowd_I<CROWD & chi_I<CHI & ~on_galaxy. " + " || ".join(desc)),
        "sharp_zp": (f"centre MU0 of the star_complete window used for the row; pass 1: per-patch median sharp_I of "
                     f"star_paper stars with {sc['sharp_zp_mag'][0]}<I<{sc['sharp_zp_mag'][1]} and MER PLP>{sc['sharp_zp_plp']} "
                     f"(patches with <{sc['sharp_zp_min_stars']} such stars: median over patches, sharp_zp_nstar = 0)"),
        "stars_v": f"star_complete & ~(mer_object_id != 0 & mer_point_like_prob <= {sc['mer_veto_plp']})  [MER point-like veto]",
        "star_complete_plp": f"star_complete | (mer_object_id != 0 & mer_point_like_prob > {sc['mer_add_plp']})",
        "stars_v_plp": f"stars_v | (mer_object_id != 0 & mer_point_like_prob > {sc['mer_add_plp']})",
        "magtot": ("magtot_b / mag0tot_b = mag_b / mag0_b + delta_b, total-flux AB (99 = not measured); "
                   + ", ".join(f"{b} {ee[b]['delta']:+.3f} +- {ee[b]['err']:.3f}" for b in "IJH" if b in ee)
                   + f" ({os.path.basename(ee_path)})"
                   + (f"; magtot_{'/'.join(sorted(set(no_ee)))} = NaN: no total-flux correction measured for that band"
                      if no_ee else "")),
        "science_range": SCIENCE_RANGE,
    }


def apply_to_parquet(src, dst, sc=None, npass=None):
    """Recompute the science columns of an existing merged parquet (``npass`` sets ``pass`` if the file has none)."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    t = pq.read_table(src)
    md = dict(t.schema.metadata or {})
    cat = t.to_pandas()
    if "pass" not in cat:
        if npass is None:
            raise SystemExit(f"{src} has no 'pass' column: give --pass 1 or 2")
        cat["pass"] = np.int8(npass)
    meta = add_columns(cat, sc)
    t2 = pa.Table.from_pandas(cat, preserve_index=False)
    md.update({k.encode(): str(v).encode() for k, v in meta.items()})
    pq.write_table(t2.replace_schema_metadata(md), dst + ".tmp")
    os.replace(dst + ".tmp", dst)
    print(f"wrote {dst}: {t2.num_rows} rows, {t2.num_columns} cols")
