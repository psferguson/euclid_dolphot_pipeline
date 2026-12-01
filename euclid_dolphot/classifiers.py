"""Star classifiers built from DOLPHOT output columns, fitted on GOODS-S with HST truth (single pass and two pass;
data/classifier_fit_{1,2}pass.json). The merge writes ``star_complete`` (and the MER-veto variants) through science.py;
this module gives the same selections for any merged DataFrame.

  complete  >= 90 % of truth stars kept (pooled GOODS-S: 91 %), contamination 13 % (1 pass) / 5 % (2 pass)
  pure      tighter window and an S/N floor (1 pass S/N >= 40.8; 2 pass 30.2 pooled) for ~10 % contamination

Both use only merged-catalogue columns (``sharp_I``, ``round_I``, ``crowd_I``, ``chi_I``, ``snr_I``, ``flag_I``,
``star_paper``, ``on_galaxy``) and never MER features. Rows are classified with the fit of their ``pass``; single-pass
rows have the window centred per patch on ``sharp_zp`` (science.sharp_zp) unless ``recentre=False``.
"""
import numpy as np

from . import science

KINDS = ("pure", "complete")


def classify(df, kind="complete", recentre=True):
    """Boolean star selection for a merged catalogue (pandas DataFrame with the merge's column names)."""
    if kind not in KINDS:
        raise ValueError(f"kind must be one of {KINDS}")
    ps = np.asarray(df["pass"]) if "pass" in df else np.ones(len(df), int)
    out = np.zeros(len(df), bool)
    for p in (1, 2):
        k = ps == p
        if not k.any():
            continue
        f, locus, _ = science.load_fit(p)
        sub = df[k]
        if p == 1 and recentre:
            locus = dict(locus, MU0=science.sharp_zp(sub)[0])
        out[k] = science.classify(sub, f[kind], locus)
    return out
