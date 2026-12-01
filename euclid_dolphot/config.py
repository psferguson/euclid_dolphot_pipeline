"""Per-field configuration: load a YAML file into a :class:`Config`.

Everything that differs between runs (field centre, region, data and work directories, frame lists, observation
subsets ("depths"), MER catalogues, DOLPHOT build, core budget) lives in the YAML file; the code has no field-specific
constants. Relative paths in the file are resolved against ``root`` (default: the current directory).

Machine-specific paths: every string in the YAML may use ``${VAR}`` or ``${VAR:-default}`` (environment variables),
and these environment variables override the file outright, so one config runs on several machines:
  EDV_ROOT          -> root                (where data/, work/ and results/ live)
  EDV_DOLPHOT_DIR   -> dolphot.dir         (DOLPHOT install prefix)
  EDV_SFD_MAP       -> sfd.map             (SFD HEALPix map; scripts/build_sfd_map.py makes it)
  EDV_SFD_PYTHON    -> sfd.python          (set it to an empty string to use the current python + healpy)

See ``configs/README.md`` for every key and ``configs/goodss.yaml`` / ``configs/ecdfs.yaml`` for annotated examples.
"""
from __future__ import annotations

import os
import re
from dataclasses import dataclass, field
from typing import Optional

import yaml
from astropy.coordinates import SkyCoord

# Filter names (ESA TAP `filter_name`) belonging to each photometry pass ("role"). VISJ is the joint (detection) run;
# every other role is a forced warm-start run at the VISJ positions (H by default; e.g. add ``Y: [NIR_Y]`` for a forced
# Y pass, which also needs NIR_Y in frame_select.filters). Role H lives in patches_H/, any other role R in patches_R/.
DEFAULT_BANDS = {"VISJ": ["VIS", "NIR_J"], "H": ["NIR_H"]}

# Automatic retries of a failed task (run_patch.Runner.run). Each step is applied on top of the config for one more
# attempt; the queue retries a task until its steps are used up, then gives up (GAVEUP marker, failed_tasks.csv).
#   margin_arcmin  rerun with another margin (the fix that worked for the NaN crash in eri6 t102037375_00 and aaublob
#                  t102032060_02; changes the chip list, so a two-pass patch reruns pass 1 too)
#   single_pass    two-pass VISJ only: give up on pass 2 and publish single-pass photometry for this patch (pass = 1 in
#                  the catalogue). Ret II / Eri VI pass-2 NaN crashes reproduced on plain retries; their pass 1 had
#                  succeeded, and Eri VI t102039200_20 was back-filled this way by hand.
#   min_matched    forced passes: drop images that matched fewer than this many alignment stars in the failed attempt's
#                  log (hypothesis for the H segfaults after "Reading <name>.xyt", HANDOFF section 2b; unverified)
#   overrides      DOLPHOT parameter overrides for the main run of this attempt
DEFAULT_RETRY = {
    "VISJ": [{"margin_arcmin": 0.6}],
    "VISJ_two_pass": [{"single_pass": True}, {"single_pass": True, "margin_arcmin": 0.6}],
    "forced": [{"min_matched": 50}, {"min_matched": 50, "margin_arcmin": 0.6}],
}

# Cost model for the plan (core-hours per patch). Evidence: eridanus_gc/dolphot_assessment/README.md section 4 (VIS+J
# 5.5-9, H forced 1, stage A 0.6 core-h/patch), queue logs of eri6_1deg / eri6_1deg_2pass / aaublob (VIS+J median 8.3-8.8
# core-h at 24 threads; pass 2 4.2 core-h at 12 threads -> core-h depends on the thread count, DOLPHOT scales poorly).
# pass1_lean_frac = cost of a lean pass 1 relative to a full VIS+J run: an estimate (HANDOFF section 1: 30-50 %), not
# yet benchmarked.
DEFAULT_COST = {"visj_core_h": 7.25, "forced_core_h": 1.0, "prep_core_h": 0.6, "pass1_lean_frac": 0.4,
                "gb_out_per_patch": 0.03}


@dataclass
class FrameSet:
    """One batch of downloaded frames (e.g. VIS+J in one directory, H in another)."""
    name: str
    raw_dir: str
    frames_csv: str                      # needs file_name, filter_name, observation_id (+ file_path, key for fetching)
    footprints_csv: Optional[str] = None  # file_name, stc_s; if None, frames_csv must contain stc_s
    fetch_log: Optional[str] = None      # a line "ALLDONE" in this log means the download has finished


@dataclass
class Depth:
    """A subset of observations processed as one independent run (separate work dir and catalogue)."""
    name: str
    work_dir: str
    observations: Optional[list] = None  # None = every frame in the frame sets
    out: Optional[str] = None            # merged parquet; default <results_dir>/<field>_<depth>_dolphot.parquet


@dataclass
class Config:
    name: str
    path: str
    root: str
    ra0: float
    dec0: float
    rmax_deg: float
    region: dict
    frame_sets: list
    chips_dir: str
    patches_csv: str
    mosaic_dir: str
    mosaics_csv: str
    results_dir: str
    depths: dict
    mosaic_key_template: Optional[str] = None
    mer: dict = field(default_factory=dict)
    bands: dict = field(default_factory=lambda: {k: list(v) for k, v in DEFAULT_BANDS.items()})
    dolphot_dir: Optional[str] = None     # install prefix; <dir>/bin is put first on PATH for every tool call
    maxnimg: int = 128                    # MAXNIMG the binary was built with (setup refuses patches above MAXNIMG-1)
    margin_arcmin: float = 0.4
    margin_overrides: dict = field(default_factory=dict)   # {patch name: margin arcmin}
    frame_pad: dict = field(default_factory=lambda: {"VISJ": 1.0, "H": 1.2})
    ref: dict = field(default_factory=lambda: {"scale": 1960, "bkg": 0, "rn": 3.2})
    cores: dict = field(default_factory=lambda: {"prep_nproc": 8, "sky_threads": 8, "jobs": 2, "threads": 32})
    queue: dict = field(default_factory=lambda: {"wait_for_stage_a": False})
    merge: dict = field(default_factory=dict)
    sfd: dict = field(default_factory=dict)
    tap: dict = field(default_factory=lambda: {"url": "https://eas.esac.esa.int/tap-server/tap"})
    frame_select: dict = field(default_factory=dict)
    mosaic_tiling: str = "wide"           # wide (102xxxxxx, 32' tiles) | deep (101xxxxxx, 15' tiles; not supported) | any
    scheduler: dict = field(default_factory=lambda: {"kind": "local"})
    stream: dict = field(default_factory=lambda: {"enabled": False})
    keep_psf: bool = True                 # keep <name>.phot.<i>.psf.fits (needed by DOLPHOT's FakeStars mode)
    two_pass: dict = field(default_factory=lambda: {"enabled": False})   # see run_patch.py / configs/README.md
    retry: dict = field(default_factory=lambda: {k: [dict(s) for s in v] for k, v in DEFAULT_RETRY.items()})
    cost: dict = field(default_factory=lambda: dict(DEFAULT_COST))
    science: dict = field(default_factory=lambda: {"enabled": True})     # science.py: columns added by the merge
    ast: dict = field(default_factory=lambda: {"enabled": False})        # ast.py: artificial-star setup
    cleanup: dict = field(default_factory=dict)                          # per-patch clean-up after DONE (run_patch)
    forced_overrides: dict = field(default_factory=dict)  # {role | "all": {DOLPHOT param: value}} for forced passes
    log_dir: Optional[str] = None         # stage logs; default = parent of chips_dir

    # -- derived -------------------------------------------------------------------------------------------------
    @property
    def centre(self) -> SkyCoord:
        return SkyCoord(self.ra0, self.dec0, unit="deg")

    @property
    def mer_dir(self) -> Optional[str]:
        """Directory the MER FINAL catalogues are downloaded to (the directory of ``mer.fits_glob``)."""
        g = self.mer.get("fits_glob")
        return os.path.dirname(g) if g else None

    @property
    def mer_keys_csv(self) -> str:
        """Table of MER catalogue S3 keys written by select-mer (``mer.keys_csv``, default next to the mosaics csv)."""
        return self.mer.get("keys_csv") or os.path.join(os.path.dirname(self.mosaics_csv), "mer_keys.csv")

    @property
    def work_dir(self) -> str:
        """Common work directory: stage logs go here (``paths.log_dir``, default the parent of the chip pool)."""
        return self.log_dir or os.path.dirname(self.chips_dir)

    @property
    def bin_dir(self) -> Optional[str]:
        return os.path.join(self.dolphot_dir, "bin") if self.dolphot_dir else None

    @property
    def dolphot_bin(self) -> str:
        return os.path.join(self.bin_dir, "dolphot") if self.bin_dir else "dolphot"

    def depth(self, name: Optional[str] = None) -> Depth:
        if name is None:
            if len(self.depths) != 1:
                raise ValueError(f"config has several depths {list(self.depths)}; pass one explicitly")
            name = next(iter(self.depths))
        return self.depths[name]

    @property
    def forced_roles(self) -> list:
        """Forced warm-start roles (every role but VISJ), in config order."""
        return [b for b in self.bands if b != "VISJ"]

    @property
    def roles(self) -> list:
        return ["VISJ"] + self.forced_roles

    def retry_steps(self, band: str) -> list:
        """Retry ladder of a task role (see DEFAULT_RETRY)."""
        if band == "VISJ":
            return list(self.retry.get("VISJ_two_pass" if self.two_pass.get("enabled") else "VISJ") or [])
        return list(self.retry.get(band, self.retry.get("forced")) or [])

    def forced_params(self, role: str) -> dict:
        """DOLPHOT parameter overrides of a forced role: ``forced_overrides['all']`` then ``forced_overrides[role]``."""
        if role == "VISJ":
            return {}
        return {**(self.forced_overrides.get("all") or {}), **(self.forced_overrides.get(role) or {})}

    def margin(self, patch: str) -> float:
        return float(self.margin_overrides.get(patch, self.margin_arcmin))

    def out_parquet(self, depth: str) -> str:
        d = self.depths[depth]
        return d.out or os.path.join(self.results_dir, f"{self.name}_{depth}_dolphot.parquet")


def expand_bands(bands):
    """Normalise ``bands:``. VISJ = the joint run. Every other role is a FORCED warm-start pass; a role listing several
    filters becomes one forced pass per filter (``H: [NIR_H, NIR_Y]`` -> H: [NIR_H] in patches_H/ and Y: [NIR_Y] in
    patches_Y/; the role of an extra filter is its band letter, or <role>_<letter> if that name is taken). A role with no
    filters (``H: []``) is dropped: no forced pass at all (e.g. VIS, J and H all in the joint run)."""
    out = {"VISJ": list(bands.get("VISJ") or [])}
    for role, filts in bands.items():
        if role == "VISJ" or not filts:
            continue
        filts = list(filts)
        out[role] = [filts[0]]
        for f in filts[1:]:
            name = f.split("_")[-1]
            if name in out or name in bands:
                name = f"{role}_{name}"
            out[name] = [f]
    return out


_VAR = re.compile(r"\$\{([A-Za-z_][A-Za-z0-9_]*)(?::-([^}]*))?\}")


def _expand(v):
    """Expand ${VAR} / ${VAR:-default} in every string of a parsed YAML tree (unset without default -> error)."""
    if isinstance(v, dict):
        return {k: _expand(x) for k, x in v.items()}
    if isinstance(v, list):
        return [_expand(x) for x in v]
    if isinstance(v, str):
        def sub(m):
            if m.group(1) in os.environ:
                return os.environ[m.group(1)]
            if m.group(2) is not None:
                return m.group(2)
            raise KeyError(f"config uses ${{{m.group(1)}}} but the environment variable is not set")
        return _VAR.sub(sub, v)
    return v


def _env_overrides(c):
    """Apply the EDV_* environment overrides (see module docstring)."""
    e = os.environ
    if e.get("EDV_ROOT"):
        c["root"] = e["EDV_ROOT"]
    if e.get("EDV_DOLPHOT_DIR"):
        c.setdefault("dolphot", {})
        c["dolphot"] = {**(c["dolphot"] or {}), "dir": e["EDV_DOLPHOT_DIR"]}
    if "EDV_SFD_MAP" in e or "EDV_SFD_PYTHON" in e:
        sfd = dict(c.get("sfd") or {})
        if e.get("EDV_SFD_MAP"):
            sfd["map"] = e["EDV_SFD_MAP"]
        if "EDV_SFD_PYTHON" in e:
            if e["EDV_SFD_PYTHON"]:
                sfd["python"] = e["EDV_SFD_PYTHON"]
            else:
                sfd.pop("python", None)
        c["sfd"] = sfd
    return c


def load_config(path: str) -> Config:
    """Read a YAML config. Paths may be relative to ``root`` (default: cwd) or absolute; ``~`` is expanded."""
    path = os.path.abspath(path)
    with open(path) as f:
        c = _env_overrides(_expand(yaml.safe_load(f)))
    root = os.path.abspath(os.path.expanduser(c.get("root") or os.getcwd()))

    def P(p):
        if p is None:
            return None
        p = os.path.expanduser(str(p))
        return p if os.path.isabs(p) else os.path.join(root, p)

    paths = c["paths"]
    fsets = [FrameSet(name=s["name"], raw_dir=P(s["raw_dir"]), frames_csv=P(s["frames_csv"]),
                      footprints_csv=P(s.get("footprints_csv")), fetch_log=P(s.get("fetch_log")))
             for s in c["frame_sets"]]
    depths = {}
    for k, v in c["depths"].items():
        v = v or {}
        depths[str(k)] = Depth(name=str(k), work_dir=P(v["work_dir"]), observations=v.get("observations"),
                               out=P(v.get("out")))
    mer = {k: P(v) for k, v in (c.get("mer") or {}).items()}
    sfd = dict(c.get("sfd") or {})
    if sfd.get("map"):
        sfd["map"] = P(sfd["map"])
    mos = c["mosaics"]
    cfg = Config(
        name=c["name"], path=path, root=root,
        ra0=float(c["centre"]["ra"]), dec0=float(c["centre"]["dec"]), rmax_deg=float(c["rmax_deg"]),
        region=c["region"], frame_sets=fsets,
        chips_dir=P(paths["chips_dir"]), patches_csv=P(paths["patches_csv"]),
        mosaic_dir=P(mos["dir"]), mosaics_csv=P(mos["csv"]), mosaic_key_template=mos.get("s3_key_template"),
        results_dir=P(paths["results_dir"]), depths=depths, mer=mer,
        dolphot_dir=P((c.get("dolphot") or {}).get("dir")),
        maxnimg=int((c.get("dolphot") or {}).get("maxnimg", 128)),
        sfd=sfd,
    )
    for key in ("margin_arcmin", "margin_overrides", "frame_pad", "ref", "cores", "queue", "merge", "tap",
                "frame_select", "scheduler", "stream", "retry", "cost", "science", "ast", "cleanup"):
        if key in c and c[key] is not None:
            cur = getattr(cfg, key)
            setattr(cfg, key, {**cur, **c[key]} if isinstance(cur, dict) else c[key])
    if c.get("bands"):
        cfg.bands = expand_bands(c["bands"])
    cfg.mosaic_tiling = str(mos.get("tiling", "wide"))
    if cfg.mosaic_tiling not in ("wide", "deep", "any"):
        raise ValueError(f"mosaics.tiling must be wide|deep|any, got {cfg.mosaic_tiling!r}")
    cfg.keep_psf = bool(c.get("keep_psf", True))
    cfg.log_dir = P(paths.get("log_dir"))
    tp = dict(c.get("two_pass") or {})
    tp["enabled"] = bool(tp.get("enabled", False))
    if tp.get("pass1_from"):
        tp["pass1_from"] = P(tp["pass1_from"])
    if tp.get("pass1_overrides") == "lean":
        from .tools import LEAN_PASS1
        tp["pass1_overrides"] = dict(LEAN_PASS1)
    elif tp.get("pass1_overrides") and not isinstance(tp["pass1_overrides"], dict):
        raise ValueError("two_pass.pass1_overrides must be 'lean' or a dict of DOLPHOT parameters")
    if tp.get("pass1_overrides") and tp.get("pass1_from"):
        raise ValueError("two_pass.pass1_overrides cannot be combined with pass1_from (pass 1 is reused, not run)")
    cfg.two_pass = tp
    cfg.margin_overrides = {str(k): float(v) for k, v in cfg.margin_overrides.items()}
    for r in cfg.forced_roles:
        cfg.frame_pad.setdefault(r, 1.2)
    fo = c.get("forced_overrides") or {}
    if not isinstance(fo, dict) or not all(isinstance(v, dict) for v in fo.values()):
        raise ValueError("forced_overrides must be a dict {role | all: {DOLPHOT parameter: value}}")
    bad = set(fo) - set(cfg.forced_roles) - {"all"}
    if bad:
        raise ValueError(f"forced_overrides has keys {sorted(bad)} that are not forced roles {cfg.forced_roles} (or 'all'); "
                         f"the joint VISJ run cannot be overridden here")
    cfg.forced_overrides = {str(k): dict(v) for k, v in fo.items()}
    if "VISJ" not in cfg.bands or not cfg.bands["VISJ"]:
        raise ValueError("bands must contain the joint role VISJ with at least one filter")
    sel_f = set(cfg.frame_select.get("filters") or ("VIS", "NIR_J", "NIR_H"))
    missing = {f for v in cfg.bands.values() for f in v} - sel_f
    if missing:
        raise ValueError(f"bands use {sorted(missing)} but frame_select.filters is {sorted(sel_f)}: add them there "
                         f"(frames of those filters would never be selected or fetched)")
    return cfg
