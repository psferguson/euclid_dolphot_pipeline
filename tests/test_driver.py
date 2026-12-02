"""driver: cost model per mode, and a full offline dry run (plan) of a strip field from synthetic tables."""
import os

import pandas as pd

from euclid_dolphot.driver import cost_estimate, run_field, status
from tests.geometry_helpers import frame_table, tile_grid


def test_cost_modes(make_config):
    single = cost_estimate(make_config(), 100)
    two = cost_estimate(make_config(two_pass={"enabled": True}), 100)
    lean = cost_estimate(make_config(two_pass={"enabled": True, "pass1_overrides": "lean"}), 100)
    linked = cost_estimate(make_config(two_pass={"enabled": True, "pass1_from": "work/x/patches"}), 100)
    assert abs(single["core_h_per_patch"] - 8.85) < 1e-9 and single["ratio_to_single"] == 1
    assert abs(two["core_h_per_patch"] - 16.1) < 1e-9
    assert abs(lean["core_h_per_patch"] - (0.6 + 7.25 * 1.4 + 1)) < 1e-9 and lean["ratio_to_single"] < 1.4
    assert abs(linked["core_h_per_patch"] - 8.25) < 1e-9          # chips already prepped by the linked run
    assert abs(single["core_h"] - 885) < 1e-6 and "h wall" in single["text"]


def test_offline_dry_run_strip(make_config, tmp_path, capsys):
    rg = {"kind": "strip", "pa_deg": 65, "phi1": [-0.6, 0.6], "phi2": [-0.15, 0.15], "step_arcmin": 1.0,
          "require_vis_coverage": True}
    cfg = make_config(region=rg, centre={"ra": 66.0, "dec": -21.0}, two_pass={"enabled": True, "pass1_overrides": "lean"})
    os.makedirs(tmp_path / "data/tfield", exist_ok=True)
    tile_grid(66.0, -21.0, n=6).to_csv(cfg.mosaics_csv, index=False)
    frame_table([(65.6, -21.2), (66.0, -21.0), (66.4, -20.8)]).to_csv(cfg.frame_sets[0].frames_csv, index=False)
    run_field(cfg, dry_run=True, list_patches=True)
    out = capsys.readouterr().out
    assert "region strip" in out and "lean pass 1" in out and "dry run: nothing done." in out
    assert "phi1" in out and "core-h/patch" in out
    assert not os.path.exists(cfg.patches_csv) and not os.path.exists(cfg.work_dir)     # nothing written
    npat = int(out.split("patches: ")[1].split()[0])
    assert npat > 5


def test_queue_status_counts_only_configured_roles(make_config):
    """A shared work dir (e.g. a forced-H re-run with role Hlow next to the finished H) must not count other roles' DONE."""
    cfg = make_config(bands={"VISJ": ["VIS", "NIR_J"], "Hlow": ["NIR_H"]}, frame_select={"filters": ["VIS", "NIR_J", "NIR_H"]})
    os.makedirs(os.path.dirname(cfg.patches_csv), exist_ok=True)
    pd.DataFrame({"name": ["p1", "p2"]}).to_csv(cfg.patches_csv, index=False)
    wd = cfg.depths["all"].work_dir
    for sub in ["patches/p1", "patches/p2", "patches_H/p1", "patches_H/p2", "patches_Hlow/p1"]:
        os.makedirs(f"{wd}/{sub}"); open(f"{wd}/{sub}/DONE", "w").close()
    assert status(cfg, "queue", ["all"]) == "3/4 tasks done"
