"""science.py: sharp_zp recentring, star_complete per pass, MER veto, eecorr total-flux columns; classifiers.classify."""
import json

import numpy as np
import pandas as pd
import pytest

from euclid_dolphot import classifiers, science


def catalogue(n_per=40, zps=(0.0, 0.12), npass=1, seed=1):
    g = np.random.default_rng(seed)
    rows = []
    for i, zp in enumerate(zps):
        snr = np.r_[np.full(20, 200.0), np.full(n_per - 20, 50.0)]
        rows.append(pd.DataFrame(dict(
            patch=f"p{i}", snr_I=snr, sharp_I=zp + g.normal(0, 0.005, n_per), round_I=0.05, crowd_I=0.02, chi_I=1.0,
            flag_I=0, star_paper=True, on_galaxy=False, mag_I=np.r_[np.full(20, 21.0), np.full(n_per - 20, 24.5)],
            mer_object_id=-np.arange(1, n_per + 1), mer_point_like_prob=0.95, mag_J=22.0, mag0_J=21.9, mag_H=99.0,
            mag0_I=20.9)))
    df = pd.concat(rows, ignore_index=True)
    df["pass"] = np.int8(npass)
    return df


def test_sharp_zp_per_patch_and_fill():
    df = catalogue(zps=(0.0, 0.12))
    zp, n = science.sharp_zp(df)
    assert abs(zp[df.patch == "p0"].mean() - 0.0) < 0.01 and abs(zp[df.patch == "p1"].mean() - 0.12) < 0.01
    assert set(n) == {20}                                # only 19 < I < 23.5 MER-confirmed stars count
    zp2, n2 = science.sharp_zp(df, {"sharp_zp_min_stars": 25})      # too few everywhere -> fill
    assert (n2 == 0).all() and np.isfinite(zp2).all()


def test_recentring_keeps_shifted_locus():
    df = catalogue(zps=(0.0, 0.12))
    science.add_columns(df)
    # recentred: the bright stars of both patches pass; the fixed single-pass window (MU0 0.085) would cut p0
    bright = df.snr_I > 100
    assert df.star_complete[bright].all()
    f, locus, _ = science.load_fit(1)
    fixed = science.classify(df, f["complete"], locus)
    assert not fixed[bright & (df.patch == "p0")].any()
    assert df.sharp_zp_nstar.max() == 20 and df.sharp_zp.dtype == np.float32


def test_two_pass_rows_use_fixed_locus():
    df = catalogue(zps=(0.0035, 0.0035), npass=2)
    meta = science.add_columns(df)
    f, locus, _ = science.load_fit(2)
    assert np.allclose(df.sharp_zp, locus["MU0"]) and df.star_complete[df.snr_I > 100].all()
    assert "pass 2" in meta["star_complete"] and "fixed locus" in meta["star_complete"]


def test_mer_veto_and_plp():
    df = catalogue()
    df.loc[0, "mer_point_like_prob"] = 0.01             # MER says galaxy -> vetoed
    df.loc[1, "mer_object_id"] = 0                       # unmatched -> kept
    df.loc[2, "mer_point_like_prob"] = np.nan            # matched without PLP -> vetoed (as the drive scripts)
    df.loc[3, ["star_paper", "mer_point_like_prob"]] = [False, 0.9]
    science.add_columns(df)
    assert df.star_complete[0] and not df.stars_v[0]
    assert df.stars_v[1] and not df.stars_v[2]
    assert not df.star_complete[3] and df.star_complete_plp[3] and df.stars_v_plp[3]


def test_total_flux_columns():
    df = catalogue()
    science.add_columns(df)
    ee = json.load(open(f"{science.DATA}/eecorr_best.json"))
    assert (ee["I"]["delta"], ee["J"]["delta"], ee["H"]["delta"]) == (-0.02, -0.05, -0.068)
    assert np.allclose(df.magtot_I, df.mag_I - 0.02) and np.allclose(df.magtot_J, 21.95) and np.allclose(df.mag0tot_J, 21.85)
    assert (df.magtot_H == 99.0).all()                   # unmeasured stays 99


def test_apply_to_parquet(tmp_path):
    df = catalogue().drop(columns="pass")
    df.to_parquet(tmp_path / "in.parquet")
    with pytest.raises(SystemExit):
        science.apply_to_parquet(str(tmp_path / "in.parquet"), str(tmp_path / "out.parquet"))
    science.apply_to_parquet(str(tmp_path / "in.parquet"), str(tmp_path / "out.parquet"), npass=1)
    import pyarrow.parquet as pq
    t = pq.read_table(tmp_path / "out.parquet")
    assert {"star_complete", "stars_v", "sharp_zp", "magtot_I"} <= set(t.column_names)
    assert b"star_complete" in t.schema.metadata and b"science_range" in t.schema.metadata


def test_classifiers_classify_matches_science():
    df = catalogue(zps=(0.0, 0.12))
    science.add_columns(df)
    assert (classifiers.classify(df, "complete") == df.star_complete.values).all()
    pure = classifiers.classify(df, "pure")
    assert pure.sum() <= df.star_complete.sum()
    with pytest.raises(ValueError):
        classifiers.classify(df, "other")


def test_y_band_has_no_total_flux_correction():
    df = catalogue()
    df["mag_Y"], df["mag0_Y"] = np.float32(22.5), np.float32(22.4)
    meta = science.add_columns(df)
    assert df.magtot_Y.isna().all() and df.mag0tot_Y.isna().all() and "magtot_Y = NaN" in meta["magtot"]
