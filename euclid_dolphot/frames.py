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


WIDE_PREFIX, DEEP_PREFIX = 102, 101      # tile_index // 1e6: wide-survey tiling (32' tiles), deep-field tiling (15')


def filter_tiling(m: pd.DataFrame, tiling="wide") -> pd.DataFrame:
    """Keep the mosaic rows of one tiling. wide = 102xxxxxx (the 30' cores the patch layout assumes); deep (101xxxxxx,
    15' tiles) is not supported by the patch layout; any = no filter (do not mix tilings in one field)."""
    if tiling == "any":
        return m
    if tiling == "deep":
        raise NotImplementedError("mosaics.tiling: deep (101xxxxxx, 15' tiles) is not supported: the patch layout "
                                  "assumes 30' tile cores (patches.TILE_HALF); use wide or any")
    if tiling != "wide":
        raise ValueError(f"tiling must be wide|deep|any, got {tiling!r}")
    return m[(m.tile_index.astype("int64") // 1_000_000) == WIDE_PREFIX].reset_index(drop=True)


def query_vis_mosaics(ra, dec, radius_deg, tap_url, release="DR1_R2", tiling="wide"):
    """VIS BGSUB mosaics (MER tiles) of one release whose tile centre lies within radius_deg of (ra, dec) -> DataFrame,
    restricted to one tiling (default wide, see :func:`filter_tiling`)."""
    filter_tiling(pd.DataFrame({"tile_index": []}), tiling)      # raises early for deep
    q = ("SELECT file_name,file_path,tile_index,ra,dec,product_type,release_name,data_set_release,creation_date,"
         "data_size,filter_name FROM dr1.mosaic_product WHERE product_type='DpdMerBksMosaic' AND filter_name='VIS' "
         f"AND release_name='{release}' AND 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{radius_deg}))")
    m = _tap(tap_url).run_sync(q, maxrec=100000).to_table().to_pandas()
    return filter_tiling(m, tiling)


# ----------------------------------------------------------------------------------------- MER catalogue listing
def s3_list(prefix, base=S3_BASE):
    """All keys under an S3 prefix of the public bucket (ListObjectsV2 XML, with continuation)."""
    import urllib.parse
    import urllib.request
    import xml.etree.ElementTree as ET
    keys, tok = [], None
    while True:
        url = f"{base}/?list-type=2&prefix={urllib.parse.quote(prefix)}" + (f"&continuation-token={urllib.parse.quote(tok)}" if tok else "")
        root = ET.fromstring(urllib.request.urlopen(url, timeout=60).read())
        ns = {"s": root.tag.split("}")[0].strip("{")}
        keys += [k.text for k in root.findall("s:Contents/s:Key", ns)]
        if (root.findtext("s:IsTruncated", namespaces=ns) or "false") != "true":
            return keys
        tok = root.findtext("s:NextContinuationToken", namespaces=ns)


def pick_mer_final(keys, tile):
    """The FINAL-CAT .fits key of a tile; if there are several versions, the one with the latest timestamp."""
    rx = re.compile(rf"EUC_MER_FINAL-CAT_TILE{int(tile)}-[0-9A-Fa-f]+_(\d{{8}}T\d+\.\d+Z)_[^/]*\.fits$")
    c = [(rx.search(k).group(1), k) for k in keys if rx.search(k)]
    return max(c)[1] if c else None


def list_mer_final(tiles, jobs=8):
    """DataFrame tile, key, file_name for the MER FINAL catalogue of each tile (S3 listing; key None -> missing)."""
    def one(t):
        return t, pick_mer_final(s3_list(f"dr1/catalogs/MER_FINAL_CATALOG/{int(t)}/"), t)
    with ThreadPoolExecutor(jobs) as ex:
        rows = list(ex.map(one, tiles))
    return pd.DataFrame([dict(tile=int(t), key=k, file_name=os.path.basename(k) if k else None) for t, k in rows])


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


def select_frames_box(query: pd.DataFrame, ra0, dec0, halfwidth_arcsec, halfheight_arcsec=None) -> pd.DataFrame:
    """Frames whose footprint polygon touches the +-halfwidth x +-halfheight box (tangent plane about the centre): any of
    a 9 x 9 grid of box points inside the polygon, or a polygon vertex inside the box. (The original test used only the
    centre and the corners, which misses a frame that straddles the middle of one box edge.)"""
    hw = halfwidth_arcsec
    hh = hw if halfheight_arcsec is None else halfheight_arcsec
    g = np.linspace(-1, 1, 9)
    pts = np.array([[a * hw, b * hh] for a in g for b in g])
    frac, cov = [], []
    for s in query.stc_s:
        x, y = tangent(*parse_stc(s).T, ra0, dec0)
        p = Path(np.c_[x, y])
        f = p.contains_points(pts).mean()
        if f == 0 and ((np.abs(x) <= hw) & (np.abs(y) <= hh)).any():
            f = 1.0 / len(pts)
        frac.append(f)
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


def select_frames_region(query: pd.DataFrame, region, step_arcmin=3.0) -> pd.DataFrame:
    """Frames whose footprint touches a strip/polygon region: a point of a ``step_arcmin`` grid over the region lies in
    the footprint, or a footprint vertex lies in the region (gnomonic plane about the region's centre; footprint edges
    are great circles, hence straight lines there)."""
    ra, dec = region.grid(step_arcmin) if hasattr(region, "grid") else region.sample()[:2]
    if not hasattr(region, "grid"):
        ra, dec = ra[::max(1, len(ra) // 20000)], dec[::max(1, len(dec) // 20000)]
    px, py = tangent(ra, dec, region.ra0, region.dec0)
    rows = []
    for s in query.stc_s:
        v = parse_stc(s)
        x, y = tangent(*v.T, region.ra0, region.dec0)
        p = Path(np.c_[x, y])
        rows.append(bool(p.contains_points(np.c_[px, py]).any() or region.contains(v[:, 0], v[:, 1]).any()))
    d = query[rows]
    return d.sort_values(["instrument_name", "filter_name", "observation_id", "frame_seq"]).reset_index(drop=True)


# ------------------------------------------------------------------------------------------------------ download
def frame_key(file_path, file_name):
    """S3 key of a catalogue row: '/data/euclid/repository_dr1/DR1/R1/NIR/3406' -> 'dr1/NIR/3406/<file_name>'."""
    return re.sub(r"^.*/DR1/R\d+/", "dr1/", file_path).rstrip("/") + "/" + file_name


def mosaic_key(tile, file_name, template="dr1/MER/{tile}/VIS/{file}"):
    return template.format(tile=tile, file=file_name)


def strip_alldone(fetch_log):
    """Remove stale ALLDONE lines so a stage A that is already waiting does not stop before this download ends."""
    if fetch_log and os.path.exists(fetch_log):
        L = open(fetch_log).read().splitlines()
        if "ALLDONE" in L:
            open(fetch_log, "w").write("".join(l + "\n" for l in L if l != "ALLDONE"))


def fetch(keys, out_dir, jobs=6, fetch_log=None, retries=5):
    """Download S3 keys into out_dir with curl (``<file>.part`` then rename, so partial files are never mistaken for
    complete ones). Skips files that already exist. Appends 'done <file>' lines and finally 'ALLDONE' to fetch_log,
    which stage A uses to know when no more frames will appear. Same behaviour as scripts/fetch_irsa.sh."""
    os.makedirs(out_dir, exist_ok=True)
    strip_alldone(fetch_log)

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
def load_frames(cfg, depths=None) -> pd.DataFrame:
    """All frames of all frame sets: file_name, filter_name, observation_id, instrument_name, stc_s, set, raw_dir.
    Footprints come from the set's footprints_csv or from an stc_s column in its frames_csv. ``depths`` (names) keeps
    only the observations of those depths (all frames if any of them has observations: null)."""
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
    fr = pd.concat(parts, ignore_index=True)
    if depths is not None:
        obs = [cfg.depths[d].observations for d in depths]
        if all(o is not None for o in obs):
            fr = fr[fr.observation_id.isin({x for o in obs for x in o})].reset_index(drop=True)
    return fr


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


# ------------------------------------------------------------------------------- config-driven selection (functions)
DEFAULT_FILTERS = ("VIS", "NIR_J", "NIR_H")     # NIR_Y is never used by the pipeline


def tap_radius(cfg, radius=None):
    """Cone radius [deg] for the TAP queries: region radius + frame_select.pad_deg (disk), or frame_select.radius_deg (box)."""
    rg = cfg.region
    if radius:
        return float(radius)
    if rg["kind"] == "disk":
        return rg["radius_deg"] + float(cfg.frame_select.get("pad_deg", 0.6))
    if rg["kind"] in ("strip", "polygon"):
        from .region import make_region
        return make_region(cfg).outer_radius_deg() + float(cfg.frame_select.get("pad_deg", 0.6))
    return float(cfg.frame_select.get("radius_deg", 0.6))


def select_frame_table(cfg, radius=None, query=None):
    """Frames touching the region, restricted to ``frame_select.observations`` and ``frame_select.filters``.
    ``query`` = an already downloaded TAP table (skips the query). Returns (selected DataFrame with S3 key, cone radius)."""
    rg = cfg.region
    rad = tap_radius(cfg, radius)
    q = query if query is not None else query_calibrated_frames(cfg.ra0, cfg.dec0, rad, cfg.tap["url"])
    if rg["kind"] == "disk":
        sel = select_frames_disk(q, cfg.ra0, cfg.dec0, rg["radius_deg"])
    elif rg["kind"] in ("strip", "polygon"):
        from .region import make_region
        sel = select_frames_region(q, make_region(cfg))
    else:
        c = np.cos(np.radians(cfg.dec0))
        sel = select_frames_box(q, cfg.ra0, cfg.dec0, abs(rg["ra"][1] - rg["ra"][0]) * 0.5 * c * 3600,
                                abs(rg["dec"][1] - rg["dec"][0]) * 0.5 * 3600)
    fs = cfg.frame_select
    sel = sel.assign(observation_id=pd.to_numeric(sel.observation_id).astype("int64"))   # TAP returns strings
    if fs.get("observations"):
        sel = sel[sel.observation_id.isin([int(o) for o in fs["observations"]])]
    sel = sel[sel.filter_name.isin(fs.get("filters") or DEFAULT_FILTERS)].reset_index(drop=True)
    sel["key"] = [frame_key(p, f) for p, f in zip(sel.file_path, sel.file_name)]
    return sel, rad


def select_mosaic_table(cfg, rad, query=None):
    """Wide-tiling DR1_R2 VIS mosaics within ``rad`` of the centre (see :func:`filter_tiling`)."""
    if query is not None:
        if "release_name" in query:
            query = query[query.release_name == "DR1_R2"]
        return filter_tiling(query, cfg.mosaic_tiling)
    return query_vis_mosaics(cfg.ra0, cfg.dec0, rad, cfg.tap["url"], tiling=cfg.mosaic_tiling)


def mosaic_keys(cfg, m):
    return [mosaic_key(t, f, cfg.mosaic_key_template or "dr1/MER/{tile}/VIS/{file}") for t, f in zip(m.tile_index, m.file_name)]
