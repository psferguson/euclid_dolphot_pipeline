"""Shared fixtures: tiny synthetic configs, .phot files and a fake DOLPHOT binary. No network, no real data."""
import json
import os
import stat
import sys
import textwrap

import numpy as np
import pytest
import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

GLOBAL_COLS = ["Extension (zero for base image)", "Chip (for three-dimensional FITS image)", "Object X position on reference image",
               "Object Y position on reference image", "Chi for fit", "Signal-to-noise", "Object sharpness", "Object roundness",
               "Direction of major axis (if not round)", "Crowding",
               "Object type (1=bright star, 2=faint, 3=elongated, 4=hot pixel, 5=extended)"]
FILTER_COLS = ["Total counts", "Total sky level", "Normalized count rate", "Normalized count rate uncertainty",
               "Instrumental VEGAMAG magnitude", "Magnitude uncertainty", "Chi", "Signal-to-noise", "Sharpness", "Roundness",
               "Crowding", "Photometry quality flag"]


def phot_columns(filters):
    return GLOBAL_COLS + [f"{c}, {f}" for f in filters for c in FILTER_COLS] + ["Measured counts, EUC_test.chip1"]


def write_phot(path, filters=("VIS_I", "NISP_J"), n=10, x=None, y=None, typ=1, snr=100.0, sharp=0.05, crowd=0.1,
               mag=22.0, fsnr=None, roundness=0.05, chi=1.0, flag=0, seed=0):
    """Write <path> and <path>.columns with ``n`` rows; scalars or arrays per quantity. Returns the array written."""
    g = np.random.default_rng(seed)
    cols = phot_columns(filters)
    a = np.zeros((n, len(cols)))
    a[:, 0], a[:, 1] = 0, 1
    a[:, 2] = g.uniform(100, 4000, n) if x is None else x
    a[:, 3] = g.uniform(100, 4000, n) if y is None else y
    a[:, 4], a[:, 5], a[:, 6], a[:, 7], a[:, 9], a[:, 10] = chi, snr, sharp, roundness, crowd, typ
    for i, f in enumerate(filters):
        o = len(GLOBAL_COLS) + i * len(FILTER_COLS)
        a[:, o + 4] = mag
        a[:, o + 5] = 0.02
        a[:, o + 6] = chi
        a[:, o + 7] = snr if fsnr is None else fsnr
        a[:, o + 8] = sharp
        a[:, o + 9] = roundness
        a[:, o + 10] = crowd
        a[:, o + 11] = flag
    np.savetxt(path, a, fmt="%.4f")
    open(f"{path}.columns", "w").write("\n".join(f"{i + 1}. {c}" for i, c in enumerate(cols)) + "\n")
    return a


@pytest.fixture
def phot_writer():
    return write_phot


BASE_CFG = dict(
    name="tfield",
    centre={"ra": 66.0, "dec": -21.0},
    rmax_deg=0.6,
    region={"kind": "disk", "radius_deg": 0.4},
    paths={"chips_dir": "work/tfield/chips", "patches_csv": "data/tfield/patches.csv", "results_dir": "results/tfield"},
    frame_sets=[{"name": "all", "raw_dir": "data/tfield/raw", "frames_csv": "data/tfield/frames.csv"}],
    mosaics={"dir": "data/tfield/mosaic", "csv": "data/tfield/mosaics.csv", "tiling": "wide"},
    depths={"all": {"observations": None, "work_dir": "work/tfield"}},
    dolphot={"dir": "dolphot", "maxnimg": 256},
    cores={"prep_nproc": 1, "sky_threads": 1, "jobs": 1, "threads": 2},
)


def _merge(a, b):
    out = dict(a)
    for k, v in b.items():
        out[k] = _merge(a[k], v) if isinstance(v, dict) and isinstance(a.get(k), dict) else v
    return out


@pytest.fixture
def make_config(tmp_path, monkeypatch):
    """make_config(**overrides) -> loaded Config rooted at tmp_path (EDV_* overrides cleared)."""
    for v in ("EDV_ROOT", "EDV_DOLPHOT_DIR", "EDV_SFD_MAP", "EDV_SFD_PYTHON"):
        monkeypatch.delenv(v, raising=False)
    from euclid_dolphot.config import load_config

    def make(name="cfg.yaml", **over):
        c = _merge(BASE_CFG, over)
        c.setdefault("root", str(tmp_path))
        p = tmp_path / name
        p.write_text(yaml.safe_dump(c))
        return load_config(str(p))
    return make


FAKE_DOLPHOT = textwrap.dedent('''\
    #!{python}
    """Fake dolphot: dolphot <out> -p<param>. Behaviour from $FAKE_DOLPHOT_JSON (state files next to it):
       crash: {{param file name: [rc, times]}}  (rc -6 -> SIGABRT, -11 -> SIGSEGV), nbright, nfaint,
       matched: [m1, m2, ...] alignment stars per image (log lines), every call appended to calls.txt"""
    import json, os, signal, sys
    sys.path.insert(0, {root!r})
    from tests.conftest import write_phot
    out, param = sys.argv[1], sys.argv[2][2:]
    bj = os.environ["FAKE_DOLPHOT_JSON"]
    sd = os.path.dirname(bj)
    beh = json.load(open(bj)) if os.path.exists(bj) else {{}}
    lines = open(param).read().splitlines()
    kv = dict((l.split("=", 1)[0].strip(), l.split("=", 1)[1].strip()) for l in lines if "=" in l)
    open(os.path.join(sd, "calls.txt"), "a").write(json.dumps(dict(out=out, param=param, cwd=os.getcwd(), kv=kv)) + "\\n")
    for i, m in enumerate(beh.get("matched", []), 1):
        print(f"image {{i}}: {{m}} matched, {{m}} used, 0.0 0.0 1.0 0.0 0.0, sig=0.5")
    sys.stdout.flush()
    crash = beh.get("crash", {{}}).get(param)
    if crash:
        st = os.path.join(sd, f"crashcount_{{param}}")
        k = int(open(st).read()) if os.path.exists(st) else 0
        if k < crash[1]:
            open(st, "w").write(str(k + 1))
            os.kill(os.getpid(), {{-6: signal.SIGABRT, -11: signal.SIGSEGV}}.get(crash[0], signal.SIGABRT))
    filters = beh.get("filters", ["VIS_I", "NISP_J"])
    if "xytfile" in kv:
        xy = [l.split() for l in open(kv["xytfile"])]
        n = len(xy)
        write_phot(out, filters=beh.get("forced_filters", ["NISP_H"]), n=n, x=[float(r[2]) for r in xy],
                   y=[float(r[3]) for r in xy])
    else:
        nb = int(beh.get("nbright", 200)); nf = int(beh.get("nfaint", 50))
        sig = float(kv.get("SigFind", 4.5))
        nf = 0 if sig >= 10 else nf
        import numpy as np
        snr = np.r_[np.full(nb, 100.0), np.full(nf, 6.0)]
        write_phot(out, filters=filters, n=nb + nf, snr=snr)
    for i in range(1, int(kv.get("Nimg", 1)) + 1):
        open(f"{{out}}.{{i}}.res.fits", "w").write("x"); open(f"{{out}}.{{i}}.psf.fits", "w").write("x")
    open(out + ".info", "w").write("info\\n")
''')


@pytest.fixture
def fake_dolphot(tmp_path, monkeypatch):
    """Directory prefix with bin/dolphot = the fake above (set cfg.dolphot_dir to it). Behaviour: write JSON to
    tmp_path/'fake'/'fake.json'; calls are logged to tmp_path/'fake'/'calls.txt' (read_calls(tmp_path/'fake'))."""
    st = tmp_path / "fake"
    st.mkdir()
    monkeypatch.setenv("FAKE_DOLPHOT_JSON", str(st / "fake.json"))
    d = tmp_path / "dolphot"
    (d / "bin").mkdir(parents=True)
    exe = d / "bin" / "dolphot"
    exe.write_text(FAKE_DOLPHOT.format(python=sys.executable, root=ROOT))
    exe.chmod(exe.stat().st_mode | stat.S_IXUSR)
    return str(d)


def read_calls(d):
    p = os.path.join(d, "calls.txt")
    return [json.loads(l) for l in open(p)] if os.path.exists(p) else []
