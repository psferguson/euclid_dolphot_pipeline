"""SFD98 E(B-V) at source positions, and the extinction coefficients used for ``mag0_*``.

The lookup uses a full-sky HEALPix map in equatorial coordinates, NEST ordering, nside 2048 (1.7'), raw SFD98 scale
(no 0.86 rescale); see ``scripts/build_sfd_map.py`` to make it from the ``dustmaps`` SFD files. Nearest pixel.
healpy is needed. If the current python has none, set ``sfd.python`` in the config to a python that does (the reference
setup keeps healpy in a separate env); the lookup then runs ``scripts/sfd_lookup.py`` in a subprocess.
"""
import os
import subprocess
import sys
import tempfile

import numpy as np

# A_band / E(B-V)_SFD98 for the Euclid bands (photometry guide): mag0 = mag - R * E(B-V)_SFD
R_EXT = {"IE": 1.83, "YE": 0.98, "JE": 0.60, "HE": 0.31}
NSIDE = 2048
SCRIPT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts", "sfd_lookup.py")


def ebv_sfd(ra, dec, sfd_cfg):
    """E(B-V)_SFD (float32) at (ra, dec) [deg]. ``sfd_cfg`` = config ``sfd:`` dict with ``map`` (and optionally
    ``python``)."""
    mp = sfd_cfg.get("map")
    if not mp:
        raise ValueError("config sfd.map (path of the SFD HEALPix map) is not set")
    py = sfd_cfg.get("python")
    if py:
        with tempfile.TemporaryDirectory() as td:
            np.save(f"{td}/rd.npy", np.vstack([ra, dec]))
            subprocess.run([py, SCRIPT, f"{td}/rd.npy", f"{td}/ebv.npy", mp], check=True)
            return np.load(f"{td}/ebv.npy")
    import healpy as hp
    m = hp.read_map(mp, nest=True, dtype=np.float32)
    return m[hp.ang2pix(NSIDE, np.asarray(ra, float), np.asarray(dec, float), nest=True, lonlat=True)]


def deredden(cat, ebv):
    """Add ebv_sfd and mag0_{I,Y,J,H} = mag - R*ebv (99 stays 99) to the catalogue, in place."""
    cat["ebv_sfd"] = ebv
    for b, k in [("I", "IE"), ("Y", "YE"), ("J", "JE"), ("H", "HE")]:
        if f"mag_{b}" in cat:
            m = cat[f"mag_{b}"].values
            cat[f"mag0_{b}"] = np.where(m < 90, m - R_EXT[k] * cat.ebv_sfd.values, 99.0).astype(np.float32)
