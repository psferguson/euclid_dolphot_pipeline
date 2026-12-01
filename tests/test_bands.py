"""Forced roles: several filters -> one forced pass each; an empty role -> no forced pass; filter consistency."""
import pytest

from euclid_dolphot.config import expand_bands


def test_expand_bands():
    assert expand_bands({"VISJ": ["VIS", "NIR_J"], "H": ["NIR_H"]}) == {"VISJ": ["VIS", "NIR_J"], "H": ["NIR_H"]}
    assert expand_bands({"VISJ": ["VIS", "NIR_J"], "H": ["NIR_H", "NIR_Y"]}) == \
        {"VISJ": ["VIS", "NIR_J"], "H": ["NIR_H"], "Y": ["NIR_Y"]}
    assert expand_bands({"VISJ": ["VIS", "NIR_J", "NIR_H"], "H": []}) == {"VISJ": ["VIS", "NIR_J", "NIR_H"]}
    assert expand_bands({"VISJ": ["VIS", "NIR_H"], "H": ["NIR_J"]}) == {"VISJ": ["VIS", "NIR_H"], "H": ["NIR_J"]}
    assert expand_bands({"VISJ": ["VIS"], "H": ["NIR_H", "NIR_Y"], "Y": ["NIR_J"]})["H_Y"] == ["NIR_Y"]


def test_config_roles(make_config):
    cfg = make_config(bands={"VISJ": ["VIS", "NIR_J", "NIR_H"], "H": []})
    assert cfg.roles == ["VISJ"] and cfg.forced_roles == []
    cfg = make_config(bands={"VISJ": ["VIS", "NIR_J"], "H": ["NIR_H", "NIR_Y"]},
                      frame_select={"filters": ["VIS", "NIR_J", "NIR_H", "NIR_Y"]})
    assert cfg.roles == ["VISJ", "H", "Y"] and cfg.frame_pad["Y"] == 1.2
    with pytest.raises(ValueError, match="frame_select.filters"):
        make_config(bands={"VISJ": ["VIS", "NIR_J"], "H": ["NIR_H", "NIR_Y"]})


def test_cost_without_forced_role(make_config):
    from euclid_dolphot.driver import cost_estimate
    e = cost_estimate(make_config(bands={"VISJ": ["VIS", "NIR_J", "NIR_H"], "H": []}), 10)
    assert abs(e["core_h_per_patch"] - (0.6 + 7.25)) < 1e-9 and "0 forced" in e["text"]
