"""Star classifiers built from DOLPHOT output columns only.  PLACEHOLDER: to be filled from the GOODS-S validation.

Two classifiers are planned (see docs/validation.md):

  pure     as few galaxies as possible (contamination <= ~10 % in each 0.5-mag bin down to where that is achievable)
  complete as many real stars as possible (>= 90 % of truth stars detected at S/N >= 5) while rejecting most galaxies

Both use only the merged-catalogue columns (``sharp_I``, ``round_I``, ``crowd_I``, ``chi_I``, ``snr_I``, ``flag_I``,
``type``, ``ring_excess`` / ``on_galaxy``, optionally the colours ``mag_I-mag_J`` and ``mag_J-mag_H``) and never MER
features, so that they run unchanged on any field. The definitions (cut values, S/N- or magnitude-dependent windows
centred on the measured stellar locus sharp_I ~ +0.06) and the measured completeness and contamination per magnitude
bin will be written here once the GOODS-S truth comparison is done.

Until then the baselines from ``starcut`` (``star_paper``, ``star_strict``) are in every catalogue.
"""
import numpy as np

KINDS = ("pure", "complete")


def classify(df, kind="pure"):
    """Boolean star selection for a merged catalogue.

    Parameters
    ----------
    df : pandas.DataFrame
        Merged catalogue (column names as in docs/pipeline.md).
    kind : {"pure", "complete"}
        Operating point.

    Returns
    -------
    numpy.ndarray of bool, one entry per row of ``df``.

    Raises
    ------
    NotImplementedError
        Always, for now: the cut definitions are not final. They will be derived on the GOODS-S catalogues (HST truth)
        per depth, and must run unchanged on the Eri VI catalogue.
    """
    if kind not in KINDS:
        raise ValueError(f"kind must be one of {KINDS}")
    raise NotImplementedError(
        "classify() is a placeholder; the pure/complete definitions will be filled in from the GOODS-S validation "
        "(docs/validation.md). Use df.star_paper / df.star_strict (& ~df.on_galaxy) meanwhile.")
