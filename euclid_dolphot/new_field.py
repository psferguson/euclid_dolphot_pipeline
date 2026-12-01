"""``edv-new-field``: write a field config from a centre and a size (and optionally build single-coverage depth sets).

The template has the defaults of the existing production configs (dolphot3.1_n256, MAXNIMG 256, margin 0.4', reference
1960/0/3.2, keep_psf, cores 2 jobs x 16 threads and prep 8 x 4, wide tiling). Depths: one depth ``all`` (all observations),
or with ``--depths-from-cover N`` N disjoint greedy single-coverage observation sets d1..dN (see :func:`cover_sets`).
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd
from matplotlib.path import Path

from . import frames as F

ROOT_DEFAULT = None     # --root default: current directory
DOLPHOT_DIR = "${EDV_DOLPHOT_DIR:-/astro/store/shire/pferguso/software/dolphot/dolphot3.1_n256}"
SFD_MAP = "${EDV_SFD_MAP:-/astro/store/shire/pferguso/projects/euclid/dr1/maps/sfd98_ebv_equ_nest_n2048.fits}"
SFD_PY = "${EDV_SFD_PYTHON:-/astro/store/shiren/conda-envs/stream_team/envs/ugali_hats/bin/python}"


def region_points(kind, ra0, dec0, radius=None, box=None, n=400, seed=1):
    """Sample points of the region as (ra, dec) arrays: a n x n grid for a box (width/height in true sky degrees), a
    uniform random sample of n*n/2 points for a disk."""
    if kind == "box":
        w, h = box
        c = np.cos(np.radians(dec0))
        gra, gde = np.meshgrid(np.linspace(ra0 - w / 2 / c, ra0 + w / 2 / c, n), np.linspace(dec0 - h / 2, dec0 + h / 2, n))
        return gra.ravel(), gde.ravel()
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    g = np.random.default_rng(seed)
    m = n * n // 2
    p = SkyCoord(ra0, dec0, unit="deg").directional_offset_by(2 * np.pi * g.random(m) * u.rad,
                                                              np.sqrt(g.random(m)) * radius * u.deg)
    return p.ra.deg, p.dec.deg


def cover_sets(frames: pd.DataFrame, ra, dec, ra0, dec0, nsets, target=0.99, min_gain=1):
    """``nsets`` disjoint observation sets, each a greedy set cover of the sample points (ra, dec) by VIS footprints:
    repeatedly add the observation covering most still-uncovered points until >= ``target`` of the points are covered
    (or no unused observation adds any); observations used by earlier sets are excluded.
    Returns (list of observation lists, list of per-set stats dicts)."""
    vis = frames[frames.filter_name == "VIS"]
    x, y = F.tangent(ra, dec, ra0, dec0)
    pts = np.c_[x, y]
    masks = {}
    for o, g in vis.groupby("observation_id"):
        m = np.zeros(len(pts), bool)
        for s in g.stc_s:
            vx, vy = F.tangent(*F.parse_stc(s).T, ra0, dec0)
            m |= Path(np.c_[vx, vy]).contains_points(pts)
        if m.any():
            masks[int(o)] = m
    used, sets, stats = set(), [], []
    for i in range(nsets):
        unc = np.ones(len(pts), bool)
        chosen = []
        cand = {o: m for o, m in masks.items() if o not in used}
        while (1 - unc.mean()) < target and cand:
            gains = {o: int((m & unc).sum()) for o, m in cand.items()}
            best = max(gains, key=lambda o: (gains[o], -o))
            if gains[best] < min_gain:
                break
            chosen.append(best)
            unc &= ~cand.pop(best)
        used |= set(chosen)
        cnt = np.sum([masks[o] for o in chosen], axis=0) if chosen else np.zeros(len(pts), int)
        cov = cnt > 0
        q = np.percentile(cnt[cov], [10, 50, 90]) if cov.any() else [0, 0, 0]
        sets.append(chosen)
        stats.append(dict(covered=float(cov.mean()), nobs=len(chosen), obs_per_point_10_50_90=[float(v) for v in q]))
    return sets, stats


TEMPLATE = """# {name}: written by edv-new-field. See configs/README.md for every key.
# Centre {ra:.5f} {dec:.5f}; {regiontxt}.
name: {name}
root: {root}
centre: {{ra: {ra:.5f}, dec: {dec:.5f}}}
rmax_deg: {rmax:.3f}            # stage A keeps chips whose centre is within this of the centre (region half-diagonal/radius + 0.12)

region:
{region}

paths:
  chips_dir: work/{name}/chips
  patches_csv: data/{name}/patches.csv
  results_dir: results/{name}

frame_sets:
  - name: all
    raw_dir: data/{name}/raw
    frames_csv: data/{name}/frames.csv
    fetch_log: data/{name}/fetch.log

frame_select:
{frame_select}
  filters: [VIS, NIR_J, NIR_H]            # no Y

mosaics:
  dir: data/{name}/mosaic
  csv: data/{name}/mosaics_query.csv
  tiling: wide                            # 102xxxxxx, 32' tiles (30' cores); deep-field tiling is not supported
  s3_key_template: "dr1/MER/{{tile}}/VIS/{{file}}"

mer:
  fits_glob: data/{name}/mer/EUC_MER_FINAL-CAT_*.fits      # filled by `edv fetch --mer`

depths:
{depths}

dolphot:
  dir: {dolphot}
  maxnimg: {maxnimg}

margin_arcmin: 0.4
frame_pad: {{VISJ: 1.0, H: 1.2}}
ref: {{scale: 1960, bkg: 0, rn: 3.2}}
keep_psf: true                            # keep <name>.phot.<i>.psf.fits (needed for artificial-star tests)

cores:
  prep_nproc: 8
  sky_threads: 4
  jobs: 2
  threads: 16
queue:
  wait_for_stage_a: false

# stream:                                 # chunked mode for large fields (edv-run-field --chunked)
#   enabled: true
#   chunk: tile
#   max_raw_gb: 400
#   lookahead: 1
# scheduler: {{kind: local}}               # or condor, see configs/README.md

merge:
  nproc: 16
  noise_match_sigma: null

sfd:
  map: {sfd}
  python: {sfdpy}
"""


def make_config_text(name, ra, dec, radius=None, box=None, root=None, observations=None, filters=None,
                     depth_sets=None, dolphot=DOLPHOT_DIR, maxnimg=256, strip=None):
    c = np.cos(np.radians(dec))
    if strip:      # dict(pa_deg, phi1, phi2) about (ra, dec)
        from .region import make_region
        rg = dict(kind="strip", pa_deg=float(strip["pa_deg"]), phi1=list(strip["phi1"]), phi2=list(strip["phi2"]))
        reg = make_region(rg, ra, dec)
        rmax = reg.outer_radius_deg() + 0.12
        region = (f"  kind: strip                             # great-circle strip, see euclid_dolphot/region.py\n"
                  f"  pa_deg: {rg['pa_deg']:g}                          # position angle of +phi1 at the centre (E of N)\n"
                  f"  phi1: [{rg['phi1'][0]:g}, {rg['phi1'][1]:g}]\n  phi2: [{rg['phi2'][0]:g}, {rg['phi2'][1]:g}]\n"
                  f"  step_arcmin: 0.5\n  require_vis_coverage: true\n  chip_pad_deg: 0.25")
        fsel = "  pad_deg: 0.6                            # TAP cone = strip outer radius + pad"
        txt = (f"strip PA {rg['pa_deg']:g}, phi1 {rg['phi1']}, phi2 {rg['phi2']} ({reg.area_deg2():.2f} deg2)")
    elif box:
        w, h = box
        rmax = float(np.hypot(w / 2, h / 2)) + 0.12
        region = (f"  kind: box\n  ra: [{ra - w / 2 / c:.3f}, {ra + w / 2 / c:.3f}]\n  dec: [{dec - h / 2:.3f}, {dec + h / 2:.3f}]\n"
                  f"  grid: 400")
        fsel = f"  radius_deg: {np.ceil((rmax + 0.5) * 10) / 10:.1f}                         # TAP cone (frame centres) around `centre`"
        txt = f"box {w} x {h} deg (sky)"
    else:
        rmax = radius + 0.12
        region = (f"  kind: disk\n  radius_deg: {radius}\n  n_sample: 400000\n  seed: 1\n  require_vis_coverage: true")
        fsel = "  pad_deg: 0.6                            # TAP cone = radius + pad (frames are ~0.7 deg wide)"
        txt = f"disk of radius {radius} deg"
    obs = observations
    if depth_sets:
        obs = sorted({o for s in depth_sets for o in s})
    if obs:
        fsel += f"\n  observations: [{', '.join(map(str, obs))}]"
    if depth_sets:
        depths = "\n".join(f"  d{i + 1}: {{observations: [{', '.join(map(str, s))}], work_dir: work/{name}_d{i + 1}}}"
                           for i, s in enumerate(depth_sets))
    else:
        depths = f"  all: {{observations: null, work_dir: work/{name}, out: results/{name}/{name}_dolphot.parquet}}"
    if strip:
        txt += "; two-pass with lean pass 1 and streaming suggested for large strips (see configs/strip_template.yaml)"
    return TEMPLATE.format(name=name, ra=ra, dec=dec, rmax=rmax, region=region, regiontxt=txt, root=os.path.abspath(root or os.getcwd()),
                           frame_select=fsel, depths=depths, dolphot=dolphot, maxnimg=maxnimg, sfd=SFD_MAP, sfdpy=SFD_PY)


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="Write configs/NAME.yaml for a field given a centre and a size.")
    ap.add_argument("--name", required=True)
    ap.add_argument("--ra", type=float, required=True)
    ap.add_argument("--dec", type=float, required=True)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--radius", type=float, help="disk radius [deg]")
    g.add_argument("--strip", type=float, nargs=5, metavar=("PA_DEG", "PHI1_MIN", "PHI1_MAX", "PHI2_MIN", "PHI2_MAX"),
                   help="great-circle strip about --ra/--dec: PA of +phi1 (E of N) and phi1, phi2 ranges [deg]")
    g.add_argument("--box", type=float, nargs=2, metavar=("WIDTH_DEG", "HEIGHT_DEG"), help="box size on the sky [deg]")
    ap.add_argument("--root", help="data/work root directory written to the config (default: current directory)")
    ap.add_argument("--out", default="configs", help="directory for the written yaml (default: configs)")
    ap.add_argument("--observations", type=int, nargs="+", help="restrict to these observation ids")
    ap.add_argument("--filters", nargs="+", help="filter_name values (default VIS NIR_J NIR_H; written to the config)")
    ap.add_argument("--depths-from-cover", type=int, metavar="N",
                    help="query TAP and build N disjoint single-coverage observation sets as depths d1..dN")
    ap.add_argument("--dolphot-dir", default=DOLPHOT_DIR)
    ap.add_argument("--maxnimg", type=int, default=256)
    ap.add_argument("--tap-url", default="https://eas.esac.esa.int/tap-server/tap")
    a = ap.parse_args(argv)
    sets = None
    if a.depths_from_cover:
        if a.strip:
            raise SystemExit("--depths-from-cover is not implemented for --strip")
        if a.box:
            rad = float(np.hypot(*a.box) / 2) + 0.6
        else:
            rad = a.radius + 0.6
        q = F.query_calibrated_frames(a.ra, a.dec, rad, a.tap_url)
        q["observation_id"] = pd.to_numeric(q.observation_id).astype("int64")
        have = q.groupby("observation_id").filter_name.agg(set)
        ok = [o for o, s in have.items() if {"VIS", "NIR_J", "NIR_H"} <= s]
        q = q[q.observation_id.isin(ok)]
        ra, dec = region_points("box" if a.box else "disk", a.ra, a.dec, a.radius, a.box)
        sets, stats = cover_sets(q, ra, dec, a.ra, a.dec, a.depths_from_cover)
        for i, (s, st) in enumerate(zip(sets, stats)):
            print(f"d{i + 1}: {s}  covered {st['covered']:.3f}, {st['nobs']} obs, obs per point 10/50/90% = "
                  f"{'/'.join(f'{v:g}' for v in st['obs_per_point_10_50_90'])}")
    strip = dict(pa_deg=a.strip[0], phi1=a.strip[1:3], phi2=a.strip[3:5]) if a.strip else None
    txt = make_config_text(a.name, a.ra, a.dec, a.radius, a.box, a.root, a.observations, a.filters, sets, a.dolphot_dir,
                           a.maxnimg, strip)
    if a.filters:
        txt = txt.replace("filters: [VIS, NIR_J, NIR_H]", f"filters: [{', '.join(a.filters)}]")
    os.makedirs(a.out, exist_ok=True)
    path = os.path.join(a.out, f"{a.name}.yaml")
    open(path, "w").write(txt)
    print("wrote", path)
    print(f"next: edv-run-field --config {path} --dry-run")


if __name__ == "__main__":
    main()
