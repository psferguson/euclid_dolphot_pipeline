"""Synthetic tiles, frame footprints and tables for geometry tests."""
import numpy as np
import pandas as pd


def tile_grid(ra0, dec0, n=6, step=0.5):
    """Wide-tiling-like table of n x n tile centres around (ra0, dec0), ``step`` deg apart (true sky)."""
    rows = []
    k = 0
    for j in range(n):
        dec = dec0 + (j - (n - 1) / 2) * step
        for i in range(n):
            ra = ra0 + (i - (n - 1) / 2) * step / np.cos(np.radians(dec))
            rows.append(dict(file_name=f"EUC_MER_BGSUB-MOSAIC-VIS_TILE{102000000 + k}.fits", tile_index=102000000 + k,
                             ra=ra, dec=dec))
            k += 1
    return pd.DataFrame(rows)


def square_stc(ra, dec, half=0.35):
    c = np.cos(np.radians(dec))
    v = [(ra - half / c, dec - half), (ra + half / c, dec - half), (ra + half / c, dec + half), (ra - half / c, dec + half)]
    return "Polygon J2000 " + " ".join(f"{a:.6f} {b:.6f}" for a, b in v)


def frame_table(centres, filters=("VIS", "NIR_J", "NIR_H")):
    rows = []
    for k, (ra, dec) in enumerate(centres):
        for f in filters:
            inst = "VIS" if f == "VIS" else "NISP"
            name = f"EUC_VIS_SWL-DET-{k}.fits" if f == "VIS" else f"EUC_NIR_W-CAL-IMAGE_{f[-1]}-{k}.fits"
            rows.append(dict(file_name=name, filter_name=f, instrument_name=inst, observation_id=1000 + k, frame_seq=0,
                             stc_s=square_stc(ra, dec), file_path=f"/data/DR1/R1/{inst}/{1000 + k}"))
    return pd.DataFrame(rows)
