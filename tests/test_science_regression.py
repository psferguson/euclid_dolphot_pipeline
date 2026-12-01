"""Integration: science.add_columns reproduces the published Ret II catalogues' star_complete / sharp_zp / stars_v /
magtot columns (made by the project scripts prep_drive_catalog.py). Needs the project data tree (gondor/arnor)."""
import os

import numpy as np
import pandas as pd
import pytest

from euclid_dolphot import science

R = "/astro/store/shire/pferguso/projects/euclid/dr1/dolphot/results/ret2_1deg"
COLS = ["patch", "snr_I", "sharp_I", "round_I", "crowd_I", "chi_I", "flag_I", "star_paper", "on_galaxy", "mag_I", "mag_J",
        "mag_H", "mer_object_id", "mer_point_like_prob"]


@pytest.mark.integration
@pytest.mark.parametrize("fname,npass", [("ret2_1deg_dolphot.zstd.parquet", 1), ("ret2_1deg_2pass_dolphot.parquet", 2)])
def test_reproduces_published(fname, npass):
    path = f"{R}/{fname}"
    if not os.path.exists(path):
        pytest.skip("project data not on this machine")
    import pyarrow.parquet as pq
    have = pq.read_schema(path).names
    pub = [c for c in ("star_complete", "sharp_zp", "stars_v", "star_complete_plp", "magtot_I", "magtot_J") if c in have]
    if "star_complete" not in pub:
        pytest.skip(f"{fname} has no published star_complete")
    d = pd.read_parquet(path, columns=COLS + pub)
    ref = d[pub].copy()
    d = d.drop(columns=pub)
    d["pass"] = np.int8(npass)
    science.add_columns(d)
    agree = (d.star_complete.values == ref.star_complete.values).mean()
    assert agree > 0.9999, agree
    if "sharp_zp" in pub:
        assert np.allclose(d.sharp_zp, ref.sharp_zp, atol=1e-6)
    if "magtot_J" in pub:
        assert np.allclose(d.magtot_J, ref.magtot_J, atol=1e-5)
