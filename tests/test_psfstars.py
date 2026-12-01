"""psfstars.select (S/N relaxation, last-resort step), pass2_param, compare_dirs."""
import os

import numpy as np

from euclid_dolphot import psfstars


def phot(tmp_path, snr, typ=1, sharp=0.05, crowd=0.1, fsnr=50.0):
    from tests.conftest import write_phot
    p = str(tmp_path / "x.phot")
    write_phot(p, n=len(snr), snr=np.asarray(snr, float), typ=typ, sharp=sharp, crowd=crowd, fsnr=fsnr)
    return p


def test_relaxation_steps(tmp_path):
    snr = [70] * 100 + [55] * 60 + [30] * 300
    n, smin, txt = psfstars.select(phot(tmp_path, snr), str(tmp_path / "o.coo"))
    assert (n, smin) == (160, 50)                      # 65 gives 100 < nmin 150, 50 gives 160
    assert len(np.loadtxt(tmp_path / "o.coo", ndmin=2)) == 160
    n, smin, _ = psfstars.select(phot(tmp_path, [70] * 200), str(tmp_path / "o.coo"))
    assert (n, smin) == (200, 65)


def test_cuts(tmp_path):
    p = phot(tmp_path, [100] * 10, typ=np.r_[[1] * 5, [2] * 5])
    assert psfstars.select(p, str(tmp_path / "o.coo"), nmin=1)[0] == 5
    p = phot(tmp_path, [100] * 10, sharp=np.r_[[0.05] * 4, [0.5] * 6])
    assert psfstars.select(p, str(tmp_path / "o.coo"), nmin=1)[0] == 4
    p = phot(tmp_path, [100] * 10, fsnr=np.r_[[50] * 3, [5] * 7])      # S/N >= 10 in every band
    assert psfstars.select(p, str(tmp_path / "o.coo"), nmin=1)[0] == 3


def test_last_resort_only_below_min_stars(tmp_path):
    p = phot(tmp_path, [20] * 30)                      # nothing at S/N >= 25
    n, smin, txt = psfstars.select(p, str(tmp_path / "o.coo"))
    assert (n, smin) == (30, 15) and "last resort" in txt
    n, smin, _ = psfstars.select(p, str(tmp_path / "o.coo"), last_resort_snr=None)
    assert (n, smin) == (0, 25)
    p = phot(tmp_path, [30] * 12 + [20] * 100)         # 12 >= min_stars at 25: unchanged behaviour, no extra step
    n, smin, txt = psfstars.select(p, str(tmp_path / "o.coo"))
    assert (n, smin) == (12, 25) and "last resort" not in txt


def test_pass2_param(tmp_path):
    src = tmp_path / "a.param"
    src.write_text("Nimg = 1\npsfstars = old\nSigFind = 4.5\n")
    psfstars.pass2_param(str(src), str(tmp_path / "b.param"), "p_psfstars.coo")
    assert (tmp_path / "b.param").read_text().splitlines() == [
        "Nimg = 1", "SigFind = 4.5", "psfstars = p_psfstars.coo", "alignstars = p_psfstars.coo", "psfoff = 0.0"]


def test_compare_dirs(tmp_path):
    for run, xs in (("a", [10, 20, 30, 40]), ("b", [10.2, 20, 31, 40])):
        os.makedirs(tmp_path / run / "p1")
        np.savetxt(tmp_path / run / "p1" / "p1_psfstars.coo", np.c_[[0] * 4, [1] * 4, xs, xs], fmt="%d %d %.3f %.3f")
    df = psfstars.compare_dirs(str(tmp_path / "a"), str(tmp_path / "b"), tol=0.5)
    assert df.iloc[0].matched == 3 and abs(df.iloc[0].overlap - 0.75) < 1e-9
