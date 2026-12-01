"""ast.ast_patches selection; new_field strip config text."""
import numpy as np
import pandas as pd
import yaml

from euclid_dolphot.ast import ast_patches
from euclid_dolphot.new_field import make_config_text


def test_ast_patches_spread(make_config):
    p = pd.DataFrame(dict(name=[f"p{i}" for i in range(25)], ra=66 + np.repeat(np.arange(5), 5) * 0.125,
                          dec=-21 + np.tile(np.arange(5), 5) * 0.125, region_frac=0.04))
    p["r_deg"] = np.hypot(p.ra - 66.25, p.dec + 20.75)
    cfg = make_config(ast={"enabled": True, "n_patches": 3})
    names = ast_patches(cfg, p)
    assert names[0] == p.sort_values("r_deg").name.iloc[0] and len(set(names)) == 3
    corners = {"p0", "p4", "p20", "p24"}
    assert set(names[1:]) <= corners                          # farthest-point: corners after the centre
    assert ast_patches(make_config(ast={"patches": ["x", "y"]}), p) == ["x", "y"]


def test_new_field_strip(tmp_path):
    txt = make_config_text("s", 66.1856, -21.1868, strip=dict(pa_deg=65, phi1=[-2, 1.5], phi2=[-0.5, 0.5]), root=str(tmp_path))
    c = yaml.safe_load(txt)
    assert c["region"]["kind"] == "strip" and c["region"]["phi1"] == [-2, 1.5] and abs(c["rmax_deg"] - 2.18) < 0.01
