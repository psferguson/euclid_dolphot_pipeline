"""Two-pass DOLPHOT: pick bona fide stars from a first-pass catalogue to feed back as ``psfstars``/``alignstars``.

Criteria follow arXiv:2611.10127 §V: object type 1 (bright star), S/N >= ``snr_band`` with a measured magnitude in every
filter, ``sharp_min`` <= sharp <= ``sharp_max``, combined crowding <= ``crowd``, and overall S/N >= the first value of
``snr_steps`` that leaves at least ``nmin`` stars (the relaxation is for sparse fields). Output lines are
``ext chip x y`` (the first four .phot columns, DOLPHOT coordinates, used with ``psfoff = 0``).

Sparse patches (HANDOFF section 3): only if the last ``snr_steps`` value still leaves fewer than ``min_stars`` stars, one
more step at overall S/N >= ``last_resort_snr`` (default 15; null disables) is tried. Patches that passed before are
therefore selected exactly as before.

Same selection as the project script ``scripts/select_psfstars.py`` used for the cand65 two-pass runs.
"""
from __future__ import annotations

import re

import numpy as np

DEFAULTS = dict(nmin=150, snr_band=10.0, sharp_min=-0.04, sharp_max=0.3, crowd=0.5, snr_steps=(65, 50, 35, 25),
                min_stars=10, last_resort_snr=15)
P2_KEYS = ("psfstars", "alignstars", "psfoff")


def select(phot, out, columns=None, **kw):
    """Write the PSF/alignment star list for ``phot`` to ``out``. Returns (n_stars, overall S/N cut used, log text)."""
    p = {**DEFAULTS, **{k: v for k, v in kw.items() if k in DEFAULTS and (v is not None or k == "last_resort_snr")}}
    columns = columns or f"{phot}.columns"
    desc = [re.sub(r"^\d+\.\s*", "", c) for c in open(columns).read().splitlines()]
    ncol = next((i for i, d in enumerate(desc) if "EUC_" in d), len(desc))     # global + per-filter columns only
    ph = np.loadtxt(phot, usecols=range(ncol), ndmin=2)
    col = lambda n: ph[:, desc.index(n)]
    filters = list(dict.fromkeys(m.group(2) for d in desc[:ncol]
                                 if (m := re.match(r"Instrumental (AB|VEGA)MAG magnitude, (\S+)$", d))))
    sel0 = ((col("Object type (1=bright star, 2=faint, 3=elongated, 4=hot pixel, 5=extended)") == 1)
            & (col("Object sharpness") >= p["sharp_min"]) & (col("Object sharpness") <= p["sharp_max"])
            & (col("Crowding") <= p["crowd"]))
    for f in filters:
        mag = col(next(d for d in desc if re.match(rf"Instrumental (AB|VEGA)MAG magnitude, {f}$", d)))
        sel0 &= (col(f"Signal-to-noise, {f}") >= p["snr_band"]) & (mag < 90)
    lines = [f"filters {filters}: {int(sel0.sum())} type-1 stars with S/N>={p['snr_band']} in every band, "
             f"{p['sharp_min']}<=sharp<={p['sharp_max']}, crowd<={p['crowd']}"]
    snr = col("Signal-to-noise")
    for smin in p["snr_steps"]:
        sel = sel0 & (snr >= smin)
        lines.append(f"  overall S/N >= {smin}: {int(sel.sum())}")
        if sel.sum() >= p["nmin"]:
            break
    if sel.sum() < p["min_stars"] and p["last_resort_snr"] and p["last_resort_snr"] < smin:
        smin = p["last_resort_snr"]
        sel = sel0 & (snr >= smin)
        lines.append(f"  last resort overall S/N >= {smin}: {int(sel.sum())}")
    np.savetxt(out, ph[sel][:, :4], fmt="%d %d %.3f %.3f")
    lines.append(f"wrote {int(sel.sum())} stars (overall S/N >= {smin}) to {out}")
    return int(sel.sum()), smin, "\n".join(lines)


def pass2_param(param_in, param_out, coo):
    """Copy a dolphot.param, replacing any psfstars/alignstars/psfoff lines by the pass-2 ones."""
    keep = [l for l in open(param_in).read().splitlines()
            if not re.match(rf"^\s*({'|'.join(P2_KEYS)})\s*=", l)]
    open(param_out, "w").write("\n".join(keep + [f"psfstars = {coo}", f"alignstars = {coo}", "psfoff = 0.0"]) + "\n")


def compare_dirs(dir_a, dir_b, tol=0.5):
    """Per patch present in both: stars in A, in B, matched within ``tol`` px, overlap = matched / max(nA, nB), and the
    overall S/N step used (from <name>_psfstars.log). The lean pass-1 check of HANDOFF section 1 (overlap > 90 %)."""
    import glob
    import os
    import pandas as pd
    from scipy.spatial import cKDTree
    rows = []
    for fa in sorted(glob.glob(f"{dir_a}/*/*_psfstars.coo")):
        name = os.path.basename(os.path.dirname(fa))
        fb = f"{dir_b}/{name}/{name}_psfstars.coo"
        if not os.path.exists(fb):
            continue
        a, b = np.loadtxt(fa, ndmin=2), np.loadtxt(fb, ndmin=2)
        m = 0
        if len(a) and len(b):
            dist, _ = cKDTree(b[:, 2:4]).query(a[:, 2:4])
            m = int((dist <= tol).sum())
        step = lambda f: (re.findall(r"overall S/N >= (\S+)\)", open(f).read()) or ["?"])[-1] if os.path.exists(f) else "?"
        rows.append(dict(patch=name, n_a=len(a), n_b=len(b), matched=m, overlap=m / max(len(a), len(b), 1),
                         snr_a=step(fa.replace(".coo", ".log")), snr_b=step(fb.replace(".coo", ".log"))))
    df = pd.DataFrame(rows)
    if len(df):
        print(df.round(3).to_string(index=False))
        print(f"{len(df)} patches; median overlap {df.overlap.median():.3f}; {int((df.overlap < 0.9).sum())} below 0.9")
    else:
        print("no patch has a PSF-star list in both directories")
    return df
