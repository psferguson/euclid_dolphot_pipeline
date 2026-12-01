"""merge.do_patch: owner cut, forced-role columns (cfg.bands roles incl. the aaublob VIS+H joint / J forced case),
row-alignment check, per-patch pass column."""
import json
import os

import numpy as np
import pandas as pd
import pytest
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

from euclid_dolphot import merge as M
from tests.conftest import write_phot


def setup_patch(tmp_path, cfg, forced_filters=("NISP_H",), joint=("VIS_I", "NISP_J"), forced_n=None, prov=None):
    tile = SkyCoord(66.0, -21.0, unit="deg")
    mq = pd.DataFrame(dict(file_name=["m.fits"], tile_index=[102000001], ra=[66.0], dec=[-21.0]))
    cen = tile.spherical_offsets_by(-3.75 / 60 * __import__("astropy.units", fromlist=["deg"]).deg,
                                    3.75 / 60 * __import__("astropy.units", fromlist=["deg"]).deg)
    pat = pd.DataFrame(dict(name=["t102000001_12"], tile=[102000001], ix=[1], iy=[2], ra=[cen.ra.deg], dec=[cen.dec.deg],
                            mosaic=["m.fits"]))
    W = cfg.depth().work_dir
    d = f"{W}/patches/t102000001_12"
    os.makedirs(d)
    w = WCS(naxis=2)
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.crval = [cen.ra.deg, cen.dec.deg]
    w.wcs.crpix = [2590.5, 2590.5]
    w.wcs.cdelt = [-0.1 / 3600, 0.1 / 3600]
    fits.PrimaryHDU(np.zeros((4, 4), np.float32), w.to_header()).writeto(f"{d}/ref_vis.fits")
    x = np.r_[np.full(5, 2590.0), np.full(3, 2590.0 + 3000)]          # 3 rows 300" east: outside the 225" core
    y = np.r_[2400.0 + 50 * np.arange(5), np.full(3, 2590.0)]
    write_phot(f"{d}/t102000001_12.phot", filters=joint, n=8, x=x, y=y, mag=22.0)
    open(f"{d}/DONE", "w").write("x")
    if prov:
        json.dump(prov, open(f"{d}/provenance.json", "w"))
    for role, filt in zip(cfg.forced_roles, [forced_filters]):
        h = f"{W}/{'patches_H' if role == 'H' else 'patches_' + role}/t102000001_12"
        os.makedirs(h)
        n = forced_n or 8
        write_phot(f"{h}/t102000001_12.phot", filters=filt, n=n, x=x[:n], y=y[:n], mag=23.0)
        open(f"{h}/DONE", "w").write("x")
    M._CTX.update(cfg=cfg, W=W, patches=pat, mq=mq, tiles=SkyCoord(mq.ra.values, mq.dec.values, unit="deg"), mer=None)


def test_owner_cut_and_forced_h(tmp_path, make_config):
    cfg = make_config()
    setup_patch(tmp_path, cfg)
    name, df, c, r, todo = M.do_patch("t102000001_12", with_mer=False, with_ring=False)
    assert len(df) == 5                                        # margin rows dropped
    assert np.allclose(df.mag_I, 22) and np.allclose(df.mag_J, 22) and np.allclose(df.mag_H, 23)
    assert {"snr_H", "flag_H", "star_paper", "star_strict", "galaxy"} <= set(df.columns)
    assert (df["pass"] == 1).all()


def test_aaublob_bands_joint_h_forced_j(tmp_path, make_config):
    cfg = make_config(bands={"VISJ": ["VIS", "NIR_H"], "H": ["NIR_J"]})
    setup_patch(tmp_path, cfg, forced_filters=("NISP_J",), joint=("VIS_I", "NISP_H"))
    _, df, *_ = M.do_patch("t102000001_12", with_mer=False, with_ring=False)
    assert np.allclose(df.mag_H, 22) and np.allclose(df.mag_J, 23)


def test_forced_rows_must_line_up(tmp_path, make_config):
    cfg = make_config()
    setup_patch(tmp_path, cfg, forced_n=7)
    with pytest.raises(RuntimeError, match="line up"):
        M.do_patch("t102000001_12", with_mer=False, with_ring=False)


def test_pass_column_from_provenance(tmp_path, make_config):
    cfg = make_config(two_pass={"enabled": True})
    setup_patch(tmp_path, cfg, prov={"pass": 1, "fallback": "too_few_psfstars (8)"})
    _, df, *_ = M.do_patch("t102000001_12", with_mer=False, with_ring=False)
    assert (df["pass"] == 1).all() and df["pass"].dtype == np.int8


def test_pass_default_two_pass(tmp_path, make_config):
    cfg = make_config(two_pass={"enabled": True})
    setup_patch(tmp_path, cfg)
    _, df, *_ = M.do_patch("t102000001_12", with_mer=False, with_ring=False)
    assert (df["pass"] == 2).all()


def test_forced_y_role_columns(tmp_path, make_config):
    """H: [NIR_H, NIR_Y] -> two forced passes (patches_H, patches_Y); the merge adds mag_H and mag_Y."""
    cfg = make_config(bands={"VISJ": ["VIS", "NIR_J"], "H": ["NIR_H", "NIR_Y"]},
                      frame_select={"filters": ["VIS", "NIR_J", "NIR_H", "NIR_Y"]})
    assert cfg.forced_roles == ["H", "Y"]
    setup_patch(tmp_path, cfg)                                     # writes patches_H with NISP_H
    W = cfg.depth().work_dir
    vis = f"{W}/patches/t102000001_12/t102000001_12.phot"
    a = np.loadtxt(vis)
    y = f"{W}/patches_Y/t102000001_12"
    os.makedirs(y)
    write_phot(f"{y}/t102000001_12.phot", filters=("NISP_Y",), n=len(a), x=a[:, 2], y=a[:, 3], mag=22.7)
    open(f"{y}/DONE", "w").write("x")
    _, df, *_ = M.do_patch("t102000001_12", with_mer=False, with_ring=False)
    assert np.allclose(df.mag_Y, 22.7) and np.allclose(df.mag_H, 23) and {"snr_Y", "flag_Y", "sharp_Y"} <= set(df.columns)
    from euclid_dolphot import sfd
    assert sfd.R_EXT["YE"] == 0.98
