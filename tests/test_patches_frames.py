"""Patch ownership (owner rule) and layouts for disk / box / strip; frame footprint selection; TAP radius."""
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

from euclid_dolphot import frames as F
from euclid_dolphot.patches import build_layout, owner
from euclid_dolphot.region import make_region
from tests.geometry_helpers import frame_table, square_stc, tile_grid


def test_owner_unique_and_patch_index():
    t = tile_grid(10.0, 0.0, n=2, step=0.5)
    tiles = SkyCoord(t.ra.values, t.dec.values, unit="deg")
    g = np.random.default_rng(0)
    pts = SkyCoord(10 + g.uniform(-0.4, 0.4, 2000), g.uniform(-0.4, 0.4, 2000), unit="deg")
    k, x, y, ix, iy = owner(pts, tiles)
    assert (np.maximum(np.abs(x), np.abs(y)) <= 15.0 + 1e-6).all()          # owned points lie in the 30' core
    assert ix.min() >= 0 and ix.max() <= 3 and iy.min() >= 0 and iy.max() <= 3
    k1, *_ = owner(SkyCoord([t.ra[0] + 0.01], [t.dec[0] + 0.01], unit="deg"), tiles)
    assert k1[0] == 0
    _, x, y, ix, iy = owner(SkyCoord([t.ra[0]], [t.dec[0] + 0.1], unit="deg"), tiles)   # 6' north of centre
    assert (ix[0], iy[0]) == (2, 2)


def layout(make_config, tmp_path, region, centre=(66.0, -21.0), n=8):
    t = tile_grid(*centre, n=n)
    (tmp_path / "data/tfield").mkdir(parents=True, exist_ok=True)
    t.to_csv(tmp_path / "data/tfield/mosaics.csv", index=False)
    cfg = make_config(region=region, centre={"ra": centre[0], "dec": centre[1]})
    return cfg, build_layout(cfg, verbose=False)


def test_disk_layout(make_config, tmp_path):
    cfg, p = layout(make_config, tmp_path, {"kind": "disk", "radius_deg": 0.3, "n_sample": 20000})
    assert p.name.is_unique and (np.diff(p.r_deg) >= 0).all() and 8 <= len(p) <= 40
    assert p.name.str.match(r"^t\d+_[0-3][0-3]$").all()


def test_strip_layout_covers_region(make_config, tmp_path):
    rg = {"kind": "strip", "pa_deg": 65, "phi1": [-0.8, 0.6], "phi2": [-0.2, 0.2], "step_arcmin": 1.0}
    cfg, p = layout(make_config, tmp_path, rg)
    assert abs(p.region_frac.sum() - 1) < 1e-9 and p.name.is_unique
    r = make_region(cfg)
    # every patch centre is within a patch half-diagonal (0.09 deg) of the strip
    assert r.contains(p.ra.values, p.dec.values, pad_deg=0.09).all()
    # ~ area / patch area patches, plus partial edge patches
    assert r.area_deg2() / (7.5 / 60) ** 2 <= len(p) <= 2.5 * r.area_deg2() / (7.5 / 60) ** 2


def test_box_layout_region_frac(make_config, tmp_path):
    cfg, p = layout(make_config, tmp_path, {"kind": "box", "ra": [65.8, 66.2], "dec": [-21.2, -20.8], "grid": 100})
    assert abs(p.region_frac.sum() - 1) < 1e-9


def test_frame_selection_geometry():
    q = pd.DataFrame(dict(stc_s=[square_stc(66.0, -21.0), square_stc(67.5, -21.0), square_stc(66.6, -21.0)],
                          instrument_name="VIS", filter_name="VIS", observation_id=[1, 2, 3], frame_seq=0))
    d = F.select_frames_disk(q, 66.0, -21.0, 0.4)
    assert sorted(d.observation_id) == [1, 3]                # frame 3 overlaps only the disk rim
    b = F.select_frames_box(q, 66.0, -21.0, 0.2 * 3600, 0.2 * 3600)
    assert sorted(b.observation_id) == [1]
    r = make_region({"kind": "strip", "pa_deg": 90, "phi1": [-0.1, 1.2], "phi2": [-0.05, 0.05]}, 66.0, -21.0)
    s = F.select_frames_region(q, r)
    assert sorted(s.observation_id) == [1, 2, 3]
    r2 = make_region({"kind": "strip", "pa_deg": 0, "phi1": [-0.2, 0.2], "phi2": [-0.05, 0.05]}, 66.0, -21.0)
    assert sorted(F.select_frames_region(q, r2).observation_id) == [1]


def test_tap_radius(make_config):
    assert make_config(region={"kind": "disk", "radius_deg": 0.4}).region and \
        abs(F.tap_radius(make_config(region={"kind": "disk", "radius_deg": 0.4})) - 1.0) < 1e-9
    cfg = make_config(region={"kind": "strip", "pa_deg": 65, "phi1": [-2.0, 1.5], "phi2": [-0.5, 0.5]})
    assert abs(F.tap_radius(cfg) - (np.hypot(2.0, 0.5) + 0.6)) < 0.01
    assert F.parse_stc(square_stc(10, 0)).shape == (4, 2)


def test_frame_table_helper_roundtrip():
    t = frame_table([(66.0, -21.0)])
    assert set(t.filter_name) == {"VIS", "NIR_J", "NIR_H"}


def test_box_layout_across_ra_zero(make_config, tmp_path):
    """Pre-existing limitation found while writing these tests: patches._sample_region builds the box grid with
    np.linspace(ra0, ra1), so a box whose RA range wraps through 0 (ra: [359.5, 0.5]) samples the whole sky band."""
    import pytest
    pytest.xfail("box regions across RA = 0 are not supported by patches._sample_region / frames.select_frame_table "
                 "(pre-existing; use a strip or polygon region there)")
