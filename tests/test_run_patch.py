"""run_patch.PatchRunner.run with a fake DOLPHOT binary: lean pass 1, pass-2 params, single-pass fallbacks, retries,
DONE / provenance contents, clean-up. Geometry (setup) is replaced by a stub that writes the param file."""
import json
import os

import pandas as pd
import pytest

from euclid_dolphot import tools
from euclid_dolphot.run_patch import PatchRunner, matched_per_image, param_lines, role_dir
from tests.conftest import read_calls

CHIPS = ["EUC_VIS_a.chip1", "EUC_VIS_a.chip2", "EUC_NIR_J-1.chip1", "EUC_NIR_H-1.chip1", "EUC_NIR_H-2.chip1"]


def make_runner(cfg):
    R = PatchRunner.__new__(PatchRunner)
    R.cfg, R.depth = cfg, cfg.depth()
    R.patches = pd.DataFrame(dict(name=["p1"], ra=[66.0], dec=[-21.0], tile=[1], ix=[0], iy=[0]))
    R._frames_cache, R._chips_cache = {}, {}
    R.setup_calls = []

    def setup(name, band, margin=None, exclude=()):
        d = R.pdir(name, band)
        os.makedirs(d, exist_ok=True)
        chips = [c for c in CHIPS if c not in exclude and (("_H-" in c) == (band != "VISJ"))]
        extra, nin = [], None
        if band != "VISJ":
            j = pd.read_csv(f"{R.pdir(name, 'VISJ')}/{name}.phot", sep=r"\s+", header=None, usecols=[0, 1, 2, 3, 10])
            with open(f"{d}/{name}.xyt", "w") as fo:
                for e, c, x, y, t in j.itertuples(index=False):
                    fo.write(f"{e} {c} {x:.3f} {y:.3f} {t} 99.0\n")
            extra, nin = [f"xytfile = {name}.xyt"], len(j)
        open(f"{d}/dolphot.param", "w").write("\n".join(param_lines(R.cfg, band, chips, extra)) + "\n")
        R.setup_calls.append(dict(band=band, margin=margin, exclude=sorted(exclude)))
        return d, len(chips), nin
    R.setup = setup
    return R


@pytest.fixture
def runner(make_config, fake_dolphot, tmp_path):
    def mk(behaviour=None, **cfg_over):
        cfg_over.setdefault("dolphot", {"dir": fake_dolphot, "maxnimg": 256})
        cfg = make_config(**cfg_over)
        json.dump(behaviour or {}, open(tmp_path / "fake" / "fake.json", "w"))
        return make_runner(cfg)
    return mk


def params(path):
    return [l for l in open(path).read().splitlines()]


def kv(path):
    return dict((l.split("=", 1)[0].strip(), l.split("=", 1)[1].strip()) for l in params(path) if "=" in l)


def test_single_pass_done_and_provenance(runner, tmp_path):
    R = runner()
    msg = R.run("p1", "VISJ", threads=2)
    d = R.pdir("p1", "VISJ")
    assert "pass=1" in msg and open(f"{d}/DONE").read().strip().endswith(msg)
    prov = json.load(open(f"{d}/provenance.json"))
    assert prov["pass"] == 1 and prov["attempt"] == 0 and prov["nimg"] == 3 and prov["ast_param"] == "dolphot.param"
    assert set(prov) >= {"wall_s", "cpu_core_h", "host", "code", "param", "threads", "margin_arcmin"}
    assert not any(f.endswith(".res.fits") for f in os.listdir(d))              # residuals always deleted
    assert any(f.endswith(".psf.fits") for f in os.listdir(d))                   # keep_psf default
    assert R.run("p1", "VISJ") == "done"                                         # idempotent


def test_lean_pass1_params_and_untouched_pass2(runner, tmp_path):
    R = runner(two_pass={"enabled": True, "pass1_overrides": "lean"})
    msg = R.run("p1", "VISJ")
    d = R.pdir("p1", "VISJ")
    p0, p1, p2 = kv(f"{d}/dolphot.param"), kv(f"{d}/dolphot_p1.param"), kv(f"{d}/dolphot_p2.param")
    for k, v in tools.LEAN_PASS1.items():
        assert p1[k] == str(v) and p0[k] != str(v)
    strip = lambda p: {k: v for k, v in p.items() if k not in tools.LEAN_PASS1}
    assert strip(p1) == strip(p0)                                                       # nothing else changed in pass 1
    # pass 2 = the standard param + psfstars/alignstars/psfoff only (no lean settings leak into pass 2)
    assert {k: v for k, v in p2.items() if k not in ("psfstars", "alignstars", "psfoff")} == p0
    assert p2["psfstars"] == p2["alignstars"] == "p1_psfstars.coo" and p2["psfoff"] == "0.0"
    calls = read_calls(tmp_path / "fake")
    assert [c["param"] for c in calls] == ["dolphot_p1.param", "dolphot_p2.param"]
    rec = json.load(open(f"{d}/P1DONE"))
    assert rec["overrides"] == tools.LEAN_PASS1
    assert "pass=2" in msg and "pass1=own(lean)" in msg
    assert not any(f.startswith("p1_p1.phot") for f in os.listdir(d))            # pass-1 .phot dropped after DONE
    assert os.path.exists(f"{d}/p1_psfstars.coo")


def test_pass1_reused_unless_overrides_change(runner, tmp_path):
    R = runner(two_pass={"enabled": True, "keep_pass1": True})
    d = R.pdir("p1", "VISJ")
    os.makedirs(d)
    R.setup("p1", "VISJ")
    from tests.conftest import write_phot
    write_phot(f"{d}/p1_p1.phot", n=200)
    open(f"{d}/P1DONE", "w").write("2026-11-20 10:00:00\n")       # legacy marker = standard pass 1
    R.run("p1", "VISJ")
    assert [c["param"] for c in read_calls(tmp_path / "fake")] == ["dolphot_p2.param"]
    # same patch, now with lean overrides: legacy P1DONE no longer matches -> pass 1 rerun
    os.remove(f"{d}/DONE")
    R.cfg.two_pass["pass1_overrides"] = dict(tools.LEAN_PASS1)
    R.run("p1", "VISJ")
    assert [c["param"] for c in read_calls(tmp_path / "fake")][1:] == ["dolphot_p1.param", "dolphot_p2.param"]


@pytest.mark.parametrize("lean", [False, True])
def test_sparse_patch_falls_back_to_single_pass(runner, tmp_path, lean):
    tp = {"enabled": True, "min_stars": 10, **({"pass1_overrides": "lean"} if lean else {})}
    R = runner({"nbright": 5}, two_pass=tp)
    msg = R.run("p1", "VISJ")
    d = R.pdir("p1", "VISJ")
    prov = json.load(open(f"{d}/provenance.json"))
    assert prov["pass"] == 1 and prov["fallback"].startswith("too_few_psfstars") and "fallback=too_few_psfstars" in msg
    params_run = [c["param"] for c in read_calls(tmp_path / "fake")]
    if lean:      # lean pass 1 is not science quality: a standard single-pass run is made
        assert params_run == ["dolphot_p1.param", "dolphot.param"]
    else:         # standard pass 1 = the single-pass photometry: reused, no extra DOLPHOT run
        assert params_run == ["dolphot.param"]
        assert "rerun" in prov["ast_param"]
    assert os.path.exists(f"{d}/p1.phot") and not os.path.exists(f"{d}/dolphot_p2.param")


def test_sparse_patch_fails_without_fallback(runner):
    R = runner({"nbright": 5}, two_pass={"enabled": True, "fallback_to_single_pass": False})
    with pytest.raises(RuntimeError, match="PSF stars"):
        R.run("p1", "VISJ")
    d = R.pdir("p1", "VISJ")
    assert os.path.exists(f"{d}/FAILED") and len(json.load(open(f"{d}/attempts.json"))) == 1


def test_pass2_nan_crash_then_single_pass_retry(runner, tmp_path):
    R = runner({"crash": {"dolphot_p2.param": [-6, 5]}}, two_pass={"enabled": True})
    d = R.pdir("p1", "VISJ")
    with pytest.raises(RuntimeError, match="rc=-6"):
        R.run("p1", "VISJ")
    hist = json.load(open(f"{d}/attempts.json"))
    assert hist[0]["attempt"] == 0 and "rc=-6" in hist[0]["error"] and os.path.exists(f"{d}/FAILED")
    msg = R.run("p1", "VISJ")                       # attempt 1 = retry step {single_pass: true}
    prov = json.load(open(f"{d}/provenance.json"))
    assert prov["pass"] == 1 and prov["attempt"] == 1 and prov["step"] == {"single_pass": True}
    assert "attempt=1" in msg and "fallback=retry_step_single_pass" in msg
    assert not os.path.exists(f"{d}/FAILED") and os.path.exists(f"{d}/attempt0_p1.log")
    # pass 1 was standard and is reused: no extra DOLPHOT call on the retry
    assert [c["param"] for c in read_calls(tmp_path / "fake")] == ["dolphot.param", "dolphot_p2.param"]


def test_margin_retry_resets_dir(runner, tmp_path):
    R = runner({"crash": {"dolphot.param": [-6, 1]}})
    d = R.pdir("p1", "VISJ")
    with pytest.raises(RuntimeError):
        R.run("p1", "VISJ")
    open(f"{d}/ref_vis.fits", "w").write("stale")
    R.run("p1", "VISJ")                             # single-pass ladder: margin 0.6
    assert R.setup_calls[-1]["margin"] == 0.6
    assert not os.path.exists(f"{d}/ref_vis.fits")  # full reset: reference image remade for the new margin
    assert json.load(open(f"{d}/provenance.json"))["margin_arcmin"] == 0.6


def test_forced_segfault_drops_badly_aligned_images(runner, tmp_path):
    R = runner({"crash": {"dolphot.param": [-11, 1]}, "matched": [11, 4900]})
    R.cfg.two_pass = {"enabled": False}
    # VISJ first (no crash for it: separate counter key is the param name, so crash only after VISJ is done)
    json.dump({}, open(tmp_path / "fake" / "fake.json", "w"))
    R.run("p1", "VISJ")
    json.dump({"crash": {"dolphot.param": [-11, 1]}, "matched": [11, 4900]}, open(tmp_path / "fake" / "fake.json", "w"))
    with pytest.raises(RuntimeError, match="rc=-11"):
        R.run("p1", "H")
    msg = R.run("p1", "H")
    assert R.setup_calls[-1]["exclude"] == ["EUC_NIR_H-1.chip1"]           # image 1 matched 11 < 50 stars
    d = R.pdir("p1", "H")
    prov = json.load(open(f"{d}/provenance.json"))
    assert prov["excluded"] == ["EUC_NIR_H-1.chip1"] and prov["nimg"] == 1 and "attempt=1" in msg
    n_vis = sum(1 for _ in open(f"{R.pdir('p1', 'VISJ')}/p1.phot"))
    assert prov["nstar"] == n_vis                                          # still row-aligned


def test_matched_per_image(tmp_path):
    open(tmp_path / "x.param", "w").write("Nimg = 2\nimg0_file = ref_vis\nimg1_file = a\nimg2_file = b\n")
    open(tmp_path / "x.log", "w").write("22147 stars for alignment\nimage 1: 11 matched, 11 used, 0.1\n"
                                         "image 2: 4900 matched, 4900 used, 0.0\nReading x.xyt ... 5 stars\n")
    assert matched_per_image(str(tmp_path / "x.log"), str(tmp_path / "x.param")) == {"a": 11, "b": 4900}
    assert matched_per_image(str(tmp_path / "nolog"), str(tmp_path / "x.param")) == {}


def test_role_dirs():
    assert role_dir("VISJ") == "patches" and role_dir("H") == "patches_H" and role_dir("Y") == "patches_Y"


def test_override_params_and_write_param(tmp_path):
    lines = ["Nimg = 2", "SigFind = 4.5", "ApCor = 1", "psfstars = x"]
    out = tools.override_params(lines, {"SigFind": 10, "NewKey": 3})
    assert out == ["Nimg = 2", "SigFind = 10", "ApCor = 1", "psfstars = x", "NewKey = 3"]
    assert tools.override_params(lines, None) == lines
    src = tmp_path / "a.param"
    src.write_text("\n".join(lines) + "\n")
    tools.write_param(str(src), str(tmp_path / "b.param"), {"ApCor": 0}, drop_keys=("psfstars",))
    assert (tmp_path / "b.param").read_text().splitlines() == ["Nimg = 2", "SigFind = 4.5", "ApCor = 0"]


def test_param_lines_forced_overrides(make_config):
    cfg = make_config(forced_overrides={"H": {"SigFinal": 0.01}})
    vis = param_lines(cfg, "VISJ", ["a"])
    assert vis[3:] == tools.PARAM_LINES                                    # the joint run is never overridden
    h = param_lines(cfg, "H", ["b"], ["xytfile = p1.xyt"])
    assert "SigFinal = 0.01" in h and "SigFinal = 5.0" not in h and h[-1] == "xytfile = p1.xyt"
    assert len(h) == len(vis) + 1                                          # replaced in place, nothing appended
    assert param_lines(make_config(), "H", ["b"]) == ["Nimg = 1", "img0_file = ref_vis", "img1_file = b"] + tools.PARAM_LINES


def test_forced_overrides_reach_dolphot_and_provenance(runner):
    """A second H role (patches_Hlow/) with a low SigFinal next to the standard H pass: VISJ and H untouched."""
    R = runner(bands={"VISJ": ["VIS", "NIR_J"], "H": ["NIR_H"], "Hlow": ["NIR_H"]},
               forced_overrides={"Hlow": {"SigFinal": 0.01}})
    R.cfg.two_pass = {"enabled": False}
    for b in ("VISJ", "H", "Hlow"):
        R.run("p1", b)
    assert R.pdir("p1", "Hlow").endswith("patches_Hlow/p1")
    assert kv(f"{R.pdir('p1', 'Hlow')}/dolphot.param")["SigFinal"] == "0.01"
    assert kv(f"{R.pdir('p1', 'H')}/dolphot.param")["SigFinal"] == "5.0"
    assert kv(f"{R.pdir('p1', 'VISJ')}/dolphot.param")["SigFinal"] == "5.0"
    prov = json.load(open(f"{R.pdir('p1', 'Hlow')}/provenance.json"))
    assert prov["forced_overrides"] == {"SigFinal": 0.01}
    assert "forced_overrides" not in json.load(open(f"{R.pdir('p1', 'H')}/provenance.json"))
    n_vis = sum(1 for _ in open(f"{R.pdir('p1', 'VISJ')}/p1.phot"))
    assert prov["nstar"] == n_vis                                          # warm start stays row-aligned
