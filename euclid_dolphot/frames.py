"""Frame selection (ESA TAP) and download (IRSA public S3 bucket).

Data products
  * calibrated frames: VIS quadrant files (``dr1/VIS_QUAD/<obs>/EUC_VIS_SWL-DET-...fits``, 7.3 GB each) and NISP
    files (``dr1/NIR/<obs>/EUC_NIR_W-CAL-IMAGE_{Y,J,H}-...fits``, 0.8 GB each)
  * MER VIS background-subtracted mosaics (``dr1/MER/<tile>/VIS/EUC_MER_BGSUB-MOSAIC-VIS_TILE...fits``): the reference
    image for DOLPHOT
  * MER catalogues (``dr1/catalogs/MER_FINAL_CATALOG/<tile>/EUC_MER_FINAL-CAT_TILE...fits``) for the merge-time cross-match
The ESA TAP service (table ``dr1.calibrated_frame``) gives file names, paths and footprint polygons (``stc_s``);
the same files are public on https://nasa-irsa-euclid-dr1.s3.amazonaws.com/<key>.
"""
from __future__ import annotations

import os
import re
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
from matplotlib.path import Path

S3_BASE = "https://nasa-irsa-euclid-dr1.s3.amazonaws.com"
FRAME_COLS = "file_name,file_path,instrument_name,filter_name,observation_id,frame_seq,ra,dec,duration,stc_s"


# --------------------------------------------------------------------------------------------------- TAP queries
def _tap(url):
    import pyvo  # optional dependency
    return pyvo.dal.TAPService(url)


def query_calibrated_frames(ra, dec, radius_deg, tap_url, instruments=("VIS", "NISP")):
    """All DR1 calibrated frames whose centre lies within radius_deg of (ra, dec) -> DataFrame (incl. stc_s)."""
    inst = ",".join(f"'{i}'" for i in instruments)
    q = (f"SELECT {FRAME_COLS} FROM dr1.calibrated_frame WHERE instrument_name IN ({inst}) AND "
         f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{radius_deg}))")
    return _tap(tap_url).run_sync(q, maxrec=1000000).to_table().to_pandas()


def query_vis_mosaics(ra, dec, radius_deg, tap_url, release="DR1_R2"):
    """VIS BGSUB mosaics (MER tiles) whose tile centre lies within radius_deg of (ra, dec) -> DataFrame."""
    q = ("SELECT file_name,file_path,tile_index,ra,dec,product_type,release_name,data_set_release,creation_date,"
         "data_size,filter_name FROM dr1.mosaic_product WHERE product_type='DpdMerBksMosaic' AND filter_name='VIS' "
         f"AND release_name='{release}' AND 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{radius_deg}))")
    return _tap(tap_url).run_sync(q, maxrec=100000).to_table().to_pandas()


# ------------------------------------------------------------------------------------------- footprint selection
def tangent(ra, dec, ra0, dec0):
    """Gnomonic projection about (ra0, dec0), returns arcsec."""
    r, dd, r0, d0 = map(np.radians, (ra, dec, ra0, dec0))
    c = np.sin(d0) * np.sin(dd) + np.cos(d0) * np.cos(dd) * np.cos(r - r0)
    x = np.cos(dd) * np.sin(r - r0) / c
    y = (np.cos(d0) * np.sin(dd) - np.sin(d0) * np.cos(dd) * np.cos(r - r0)) / c
    return np.degrees(x) * 3600, np.degrees(y) * 3600


def parse_stc(s):
    """'Polygon J2000 ra dec ra dec ...' -> (N, 2) array of vertices [deg]."""
    return np.array(s.split()[2:], float).reshape(-1, 2)


def select_frames_box(query: pd.DataFrame, ra0, dec0, halfwidth_arcsec) -> pd.DataFrame:
    """Frames whose footprint polygon contains the box centre or a corner of a +-halfwidth box (select_frames.py)."""
    hw = halfwidth_arcsec
    pts = np.array([[0, 0], [hw, hw], [hw, -hw], [-hw, hw], [-hw, -hw]])
    frac, cov = [], []
    for s in query.stc_s:
        x, y = tangent(*parse_stc(s).T, ra0, dec0)
        p = Path(np.c_[x, y])
        frac.append(p.contains_points(pts).mean())
        cov.append(bool(p.contains_point((0, 0))))
    d = query.copy()
    d["box_frac"], d["covers_center"] = frac, cov
    return (d[d.box_frac > 0].sort_values(["instrument_name", "filter_name", "observation_id", "frame_seq"])
            .reset_index(drop=True))


def select_frames_disk(query: pd.DataFrame, ra0, dec0, radius_deg) -> pd.DataFrame:
    """Frames whose footprint intersects the disk of radius_deg about (ra0, dec0): the disk centre or a point on its
    rim lies inside the polygon, or a polygon vertex lies inside the disk (sampled test, adequate for ~0.5 deg
    frames)."""
    R = radius_deg * 3600
    ang = np.linspace(0, 2 * np.pi, 72, endpoint=False)
    rim = np.c_[R * np.cos(ang), R * np.sin(ang)]
    rows = []
    for s in query.stc_s:
        x, y = tangent(*parse_stc(s).T, ra0, dec0)
        p = Path(np.c_[x, y])
        rows.append(bool(p.contains_point((0, 0)) or p.contains_points(rim).any() or (np.hypot(x, y) < R).any()))
    d = query[rows]
    return d.sort_values(["instrument_name", "filter_name", "observation_id", "frame_seq"]).reset_index(drop=True)


# ------------------------------------------------------------------------------------------------------ download
def frame_key(file_path, file_name):
    """S3 key of a catalogue row: '/data/euclid/repository_dr1/DR1/R1/NIR/3406' -> 'dr1/NIR/3406/<file_name>'."""
    return re.sub(r"^.*/DR1/R\d+/", "dr1/", file_path).rstrip("/") + "/" + file_name


def mosaic_key(tile, file_name, template="dr1/MER/{tile}/VIS/{file}"):
    return template.format(tile=tile, file=file_name)


def fetch(keys, out_dir, jobs=6, fetch_log=None, retries=5):
    """Download S3 keys into out_dir with curl (``<file>.part`` then rename, so partial files are never mistaken for
    complete ones). Skips files that already exist. Appends 'done <file>' lines and finally 'ALLDONE' to fetch_log,
    which stage A uses to know when no more frames will appear. Same behaviour as scripts/fetch_irsa.sh."""
    os.makedirs(out_dir, exist_ok=True)

    def one(key):
        f = os.path.basename(key)
        dst = os.path.join(out_dir, f)
        if os.path.exists(dst) and os.path.getsize(dst) > 0:
            return f, True
        part = dst + ".part"
        rc = subprocess.run(["curl", "-sS", "--retry", str(retries), "-o", part, f"{S3_BASE}/{key}"]).returncode
        if rc == 0:
            os.replace(part, dst)
        return f, rc == 0

    ok = True
    with ThreadPoolExecutor(jobs) as ex:
        for f, good in ex.map(one, keys):
            ok &= good
            if fetch_log:
                with open(fetch_log, "a") as lg:
                    lg.write(("done " if good else "FAILED ") + f + "\n")
            print(("done " if good else "FAILED ") + f, flush=True)
    if fetch_log and ok:
        with open(fetch_log, "a") as lg:
            lg.write("ALLDONE\n")
    return ok


# --------------------------------------------------------------------------------------- config-driven frame table
def load_frames(cfg) -> pd.DataFrame:
    """All frames of all frame sets: file_name, filter_name, observation_id, instrument_name, stc_s, set, raw_dir.
    Footprints come from the set's footprints_csv or from an stc_s column in its frames_csv."""
    parts = []
    for fs in cfg.frame_sets:
        f = pd.read_csv(fs.frames_csv)
        if fs.footprints_csv:
            fp = pd.read_csv(fs.footprints_csv)[["file_name", "stc_s"]]
            f = f.drop(columns=[c for c in ("stc_s",) if c in f]).merge(fp, on="file_name", how="left")
        if "stc_s" not in f or f.stc_s.isna().any():
            raise ValueError(f"frame set {fs.name}: footprints (stc_s) missing for some frames")
        f["set"] = fs.name
        f["raw_dir"] = fs.raw_dir
        parts.append(f)
    return pd.concat(parts, ignore_index=True)


def build_mosaics_csv(mosaic_dir, out_csv):
    """Index the MER VIS mosaics in mosaic_dir: file_name, tile_index, ra, dec (= mosaic CRVAL, the tile TAN centre).
    Used when the field's mosaics were downloaded by file rather than listed from TAP."""
    import glob
    from astropy.io import fits
    rows = []
    for f in sorted(glob.glob(os.path.join(mosaic_dir, "EUC_MER_BGSUB-MOSAIC-VIS_TILE*.fits"))):
        h = fits.getheader(f)
        rows.append(dict(file_name=os.path.basename(f), tile_index=int(os.path.basename(f).split("TILE")[1].split("-")[0]),
                         ra=h["CRVAL1"], dec=h["CRVAL2"]))
    m = pd.DataFrame(rows)
    m.to_csv(out_csv, index=False)
    return m
