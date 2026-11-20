"""Shared DOLPHOT star/galaxy cuts on the VIS PSF-fit shape parameters.

paper  : type <= 2, |sharp_VIS| <= 0.2, roundness_VIS < 0.5, VIS S/N >= 5 (arXiv:2611.10127 + roundness)
strict : type <= 2, |sharp_VIS| <= 0.1, |roundness_VIS| < 0.3, crowding_VIS < 0.2, VIS flag == 0,
         chi_VIS < 2, VIS S/N >= 7.
The faint field "stars" that pass the paper cut have median sharp_VIS ~ -0.13: they are mostly compact
galaxies leaking through the wide sharpness window. The strict window, centred on 0, removes most of them.
galaxy : type 3/5 or sharp_VIS < -0.3 (same for both levels)
"""
import numpy as np

CUTS = ("paper", "strict")


def classify(col, level="paper"):
    """col(name) -> column array. Returns (star, galaxy) boolean masks (magnitude limits not applied)."""
    t = col("Object type (1=bright star, 2=faint, 3=elongated, 4=hot pixel, 5=extended)")
    s = col("Signal-to-noise, VIS_I"); sh = col("Sharpness, VIS_I"); rd = col("Roundness, VIS_I")
    if level == "paper":
        star = (s >= 5) & (t <= 2) & (np.abs(sh) <= 0.2) & (rd < 0.5)
    elif level == "strict":
        star = ((s >= 7) & (t <= 2) & (np.abs(sh) <= 0.1) & (np.abs(rd) < 0.3)
                & (col("Crowding, VIS_I") < 0.2) & (col("Photometry quality flag, VIS_I") == 0)
                & (col("Chi, VIS_I") < 2.0))
    else:
        raise ValueError(level)
    gal = (s >= 5) & ((t == 3) | (t == 5) | (sh < -0.3))
    return star, gal


def describe(level):
    return {"paper": "|sharp|<=0.2, round<0.5, S/N>=5",
            "strict": "|sharp|<=0.1, |round|<0.3, crowd<0.2, flag=0, chi<2, S/N>=7"}[level]
