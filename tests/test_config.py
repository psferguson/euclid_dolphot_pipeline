"""config.load_config: ${VAR:-default} expansion, EDV_* overrides, path resolution, new keys, every shipped config."""
import glob
import os

import pytest
import yaml

from euclid_dolphot import tools
from euclid_dolphot.config import DEFAULT_RETRY, _expand, load_config
from tests.conftest import ROOT


def test_expand_default_and_env(monkeypatch):
    monkeypatch.delenv("EDV_T", raising=False)
    assert _expand({"a": ["${EDV_T:-x/y}", 3]}) == {"a": ["x/y", 3]}
    monkeypatch.setenv("EDV_T", "set")
    assert _expand("p/${EDV_T:-x}/q") == "p/set/q"
    monkeypatch.delenv("EDV_T")
    with pytest.raises(KeyError, match="EDV_T"):
        _expand("${EDV_T}")


def test_paths_and_edv_overrides(make_config, tmp_path, monkeypatch):
    cfg = make_config()
    assert cfg.chips_dir == str(tmp_path / "work/tfield/chips") and cfg.work_dir == str(tmp_path / "work/tfield")
    assert cfg.dolphot_dir == str(tmp_path / "dolphot")
    monkeypatch.setenv("EDV_ROOT", str(tmp_path / "elsewhere"))
    monkeypatch.setenv("EDV_DOLPHOT_DIR", "/opt/dolphot")
    monkeypatch.setenv("EDV_SFD_PYTHON", "")
    cfg = load_config(cfg.path)
    assert cfg.root == str(tmp_path / "elsewhere") and cfg.chips_dir.startswith(str(tmp_path / "elsewhere"))
    assert cfg.dolphot_dir == "/opt/dolphot" and "python" not in cfg.sfd


def test_defaults_roles_and_retry(make_config):
    cfg = make_config()
    assert cfg.roles == ["VISJ", "H"] and cfg.forced_roles == ["H"]
    assert cfg.retry_steps("VISJ") == DEFAULT_RETRY["VISJ"] and cfg.retry_steps("H") == DEFAULT_RETRY["forced"]
    assert cfg.science["enabled"] and not cfg.ast["enabled"] and cfg.cost["visj_core_h"] > 0
    cfg2 = make_config(two_pass={"enabled": True}, bands={"VISJ": ["VIS", "NIR_J"], "H": ["NIR_H"], "Y": ["NIR_Y"]},
                       frame_select={"filters": ["VIS", "NIR_J", "NIR_H", "NIR_Y"]})
    assert cfg2.retry_steps("VISJ") == DEFAULT_RETRY["VISJ_two_pass"]
    assert cfg2.roles == ["VISJ", "H", "Y"] and cfg2.frame_pad["Y"] == 1.2 and cfg2.retry_steps("Y") == DEFAULT_RETRY["forced"]
    cfg3 = make_config(retry={"VISJ": []})
    assert cfg3.retry_steps("VISJ") == [] and cfg3.retry_steps("H") == DEFAULT_RETRY["forced"]


def test_pass1_overrides(make_config):
    assert make_config(two_pass={"enabled": True, "pass1_overrides": "lean"}).two_pass["pass1_overrides"] == tools.LEAN_PASS1
    assert make_config(two_pass={"enabled": True, "pass1_overrides": {"SigFind": 8}}).two_pass["pass1_overrides"] == {"SigFind": 8}
    with pytest.raises(ValueError, match="pass1_from"):
        make_config(two_pass={"enabled": True, "pass1_overrides": "lean", "pass1_from": "work/x/patches"})
    with pytest.raises(ValueError, match="lean"):
        make_config(two_pass={"enabled": True, "pass1_overrides": "fast"})
    with pytest.raises(ValueError, match="VISJ"):
        make_config(bands={"A": ["VIS"]})


def test_forced_overrides(make_config):
    cfg = make_config(bands={"VISJ": ["VIS", "NIR_J"], "H": ["NIR_H"], "Y": ["NIR_Y"]},
                      frame_select={"filters": ["VIS", "NIR_J", "NIR_H", "NIR_Y"]},
                      forced_overrides={"all": {"SigFinal": 0.01, "Force1": 1}, "Y": {"SigFinal": 2}})
    assert cfg.forced_params("H") == {"SigFinal": 0.01, "Force1": 1}
    assert cfg.forced_params("Y") == {"SigFinal": 2, "Force1": 1}          # role entry wins over 'all'
    assert cfg.forced_params("VISJ") == {} and make_config().forced_params("H") == {}
    with pytest.raises(ValueError, match="not forced roles"):
        make_config(forced_overrides={"VISJ": {"SigFinal": 1}})
    with pytest.raises(ValueError, match="not forced roles"):
        make_config(forced_overrides={"Q": {"SigFinal": 1}})
    with pytest.raises(ValueError, match="must be a dict"):
        make_config(forced_overrides={"H": 3})


CONFIGS = sorted(glob.glob(os.path.join(ROOT, "configs", "*.yaml")))


@pytest.mark.parametrize("path", CONFIGS, ids=[os.path.basename(p) for p in CONFIGS])
def test_shipped_configs_load(path, tmp_path, monkeypatch):
    for v in ("EDV_DOLPHOT_DIR", "EDV_SFD_MAP", "EDV_SFD_PYTHON"):
        monkeypatch.setenv(v, str(tmp_path / v))
    monkeypatch.setenv("EDV_ROOT", str(tmp_path))
    cfg = load_config(path)
    assert cfg.root == str(tmp_path)
    for p in [cfg.chips_dir, cfg.patches_csv, cfg.mosaic_dir, cfg.results_dir] + [d.work_dir for d in cfg.depths.values()]:
        assert p.startswith(str(tmp_path)), p
    assert "VISJ" in cfg.roles and cfg.region["kind"] in ("disk", "box", "strip", "polygon")
    if cfg.two_pass.get("pass1_from"):
        assert cfg.two_pass["pass1_from"].startswith(str(tmp_path))
    raw = yaml.safe_load(open(path))
    assert raw["name"] == cfg.name


def test_pilot_configs_present():
    names = {os.path.basename(p) for p in CONFIGS}
    assert {"eri_gc_pilot.yaml", "eri_gc_pilot_2pass.yaml", "eri_gc_strip.yaml", "eri_gc_pilot_hlowsig.yaml"} <= names
