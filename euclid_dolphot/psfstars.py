"""Two-pass DOLPHOT: pick bona fide stars from a first-pass catalogue to feed back as ``psfstars``/``alignstars``.

Criteria follow arXiv:2611.10127 §V: object type 1 (bright star), S/N >= ``snr_band`` with a measured magnitude in every
filter, ``sharp_min`` <= sharp <= ``sharp_max``, combined crowding <= ``crowd``, and overall S/N >= the first value of
``snr_steps`` that leaves at least ``nmin`` stars (the relaxation is for sparse fields). Output lines are
``ext chip x y`` (the first four .phot columns, DOLPHOT coordinates, used with ``psfoff = 0``).

Same selection as the project script ``scripts/select_psfstars.py`` used for the cand65 two-pass runs.
"""
from __future__ import annotations

import re

import numpy as np

DEFAULTS = dict(nmin=150, snr_band=10.0, sharp_min=-0.04, sharp_max=0.3, crowd=0.5, snr_steps=(65, 50, 35, 25))
P2_KEYS = ("psfstars", "alignstars", "psfoff")


def select(phot, out, columns=None, **kw):
    """Write the PSF/alignment star list for ``phot`` to ``out``. Returns (n_stars, overall S/N cut used, log text)."""
    p = {**DEFAULTS, **{k: v for k, v in kw.items() if k in DEFAULTS and v is not None}}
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
    np.savetxt(out, ph[sel][:, :4], fmt="%d %d %.3f %.3f")
    lines.append(f"wrote {int(sel.sum())} stars (overall S/N >= {smin}) to {out}")
    return int(sel.sum()), smin, "\n".join(lines)


def pass2_param(param_in, param_out, coo):
    """Copy a dolphot.param, replacing any psfstars/alignstars/psfoff lines by the pass-2 ones."""
    keep = [l for l in open(param_in).read().splitlines()
            if not re.match(rf"^\s*({'|'.join(P2_KEYS)})\s*=", l)]
    open(param_out, "w").write("\n".join(keep + [f"psfstars = {coo}", f"alignstars = {coo}", "psfoff = 0.0"]) + "\n")
