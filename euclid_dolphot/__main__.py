"""Command line: ``python -m euclid_dolphot <stage> --config configs/<field>.yaml [options]``

Stages (in pipeline order)
  select-frames  query ESA TAP for calibrated frames/mosaics around the field and write the frame tables
  fetch          download the frames of a frame set (or the mosaics) from the IRSA S3 bucket
  prep-frames    stage A: mask + split + calcsky into the chip pool
  patches        lay out the patches (patches.csv)
  run-patch      stage B for one patch (--depth, --band VISJ|H)
  queue          run every patch of every depth (VISJ then H)
  merge          merge the patches of one depth into the catalogue parquet

The same stages are installed as console scripts edv-<stage> (edv-select-frames, edv-fetch, edv-prep-frames,
edv-patches, edv-run-patch, edv-queue, edv-merge).
"""
import argparse
import sys

from .config import load_config


def _base(desc):
    ap = argparse.ArgumentParser(description=desc)
    ap.add_argument("--config", required=True, help="field YAML config (see configs/)")
    return ap


def main_select_frames(argv=None):
    ap = _base("Query ESA TAP for the frames (and MER mosaics) covering the field and write the frame tables.")
    ap.add_argument("--radius", type=float, help="cone radius [deg] for the TAP query (default: region radius + frame_select.pad_deg)")
    ap.add_argument("--out", help="output frames csv (default: the first frame set's frames_csv)")
    ap.add_argument("--footprints", help="also write footprints (file_name, observation_id, instrument_name, stc_s)")
    ap.add_argument("--mosaics", action="store_true", help="also write the VIS mosaic list to paths.mosaics csv")
    a = ap.parse_args(argv)
    import numpy as np
    from . import frames as F
    cfg = load_config(a.config)
    rg = cfg.region
    pad = float(cfg.frame_select.get("pad_deg", 0.6))   # frames are ~0.5 deg wide: query beyond the region edge
    if rg["kind"] == "disk":
        rad = a.radius or rg["radius_deg"] + pad
    else:
        rad = a.radius or float(cfg.frame_select.get("radius_deg", 0.6))
    q = F.query_calibrated_frames(cfg.ra0, cfg.dec0, rad, cfg.tap["url"])
    print(len(q), "frames within", rad, "deg of the centre")
    if rg["kind"] == "disk":
        sel = F.select_frames_disk(q, cfg.ra0, cfg.dec0, rg["radius_deg"])
    else:   # frames touching the region box (half-widths in arcsec about the centre)
        hw = max(abs(rg["ra"][1] - rg["ra"][0]) * 0.5 * np.cos(np.radians(cfg.dec0)), abs(rg["dec"][1] - rg["dec"][0]) * 0.5) * 3600
        sel = F.select_frames_box(q, cfg.ra0, cfg.dec0, hw)
    sel["key"] = [F.frame_key(p, f) for p, f in zip(sel.file_path, sel.file_name)]
    out = a.out or cfg.frame_sets[0].frames_csv
    sel.to_csv(out, index=False)
    print(f"{len(sel)} frames selected -> {out}")
    print(sel.groupby(["instrument_name", "filter_name"]).agg(n=("file_name", "size"), nobs=("observation_id", "nunique"),
                                                           texp=("duration", "sum")))
    if a.footprints:
        sel[["file_name", "observation_id", "instrument_name", "stc_s"]].to_csv(a.footprints, index=False)
    if a.mosaics:
        m = F.query_vis_mosaics(cfg.ra0, cfg.dec0, rad, cfg.tap["url"])
        m.to_csv(cfg.mosaics_csv, index=False)
        print(len(m), "VIS mosaics ->", cfg.mosaics_csv)


def main_fetch(argv=None):
    ap = _base("Download frames (a frame set) or the VIS mosaics from the IRSA S3 bucket.")
    ap.add_argument("--set", help="frame set name (default: first)")
    ap.add_argument("--mosaics", action="store_true", help="download the mosaics listed in paths.mosaics csv instead")
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args(argv)
    import pandas as pd
    from . import frames as F
    cfg = load_config(a.config)
    if a.mosaics:
        m = pd.read_csv(cfg.mosaics_csv)
        keys = [F.mosaic_key(t, f, cfg.mosaic_key_template or "dr1/MER/{tile}/VIS/{file}") for t, f in zip(m.tile_index, m.file_name)]
        F.fetch(keys, cfg.mosaic_dir, a.jobs)
        return
    fs = next(s for s in cfg.frame_sets if a.set in (None, s.name))
    fr = pd.read_csv(fs.frames_csv)
    keys = fr.key.tolist() if "key" in fr else [F.frame_key(p, f) for p, f in zip(fr.file_path, fr.file_name)]
    F.fetch(keys, fs.raw_dir, a.jobs, fs.fetch_log)


def main_prep_frames(argv=None):
    ap = _base("Stage A: mask + split + calcsky every frame once into the chip pool.")
    ap.add_argument("--nproc", type=int, help="frames in parallel (default cores.prep_nproc)")
    ap.add_argument("--once", action="store_true", help="process what is there and exit (do not wait for downloads)")
    a = ap.parse_args(argv)
    from . import prep_frames
    prep_frames.run(load_config(a.config), a.nproc, a.once)


def main_patches(argv=None):
    ap = _base("Lay out the patches and write paths.patches_csv.")
    ap.add_argument("--out", help="write here instead of paths.patches_csv")
    a = ap.parse_args(argv)
    from . import patches
    p = patches.write_layout(load_config(a.config), a.out)
    print(p[["name", "ra", "dec", "r_deg"]].to_string())


def main_run_patch(argv=None):
    ap = _base("Stage B for one patch.")
    ap.add_argument("name")
    ap.add_argument("--depth", help="depth key (default: the only one)")
    ap.add_argument("--band", default="VISJ", choices=["VISJ", "H"])
    ap.add_argument("--threads", type=int, help="OpenMP threads (default cores.threads)")
    ap.add_argument("--check", action="store_true", help="only report frames/chips needed and whether runnable")
    a = ap.parse_args(argv)
    from .run_patch import PatchRunner
    cfg = load_config(a.config)
    R = PatchRunner(cfg, a.depth)
    if a.check:
        ok = R.runnable(a.name, a.band)
        print(a.name, R.depth.name, a.band, len(R.frames_needed(a.name, a.band)), "frames;",
              "runnable" if ok else "waiting", f"; {len(R.chips_for(a.name, a.band))} chips" if ok else "")
    else:
        print(a.name, R.depth.name, a.band, R.run(a.name, a.band, a.threads), flush=True)


def main_queue(argv=None):
    ap = _base("Run every patch of every depth (VISJ then H), jobs x threads cores.")
    ap.add_argument("--jobs", type=int)
    ap.add_argument("--threads", type=int)
    ap.add_argument("--depths", help="comma-separated depth keys (default: all)")
    ap.add_argument("--bands", default="VISJ,H")
    a = ap.parse_args(argv)
    from .queue import run_queue
    run_queue(load_config(a.config), a.jobs, a.threads, a.depths.split(",") if a.depths else None, tuple(a.bands.split(",")))


def main_merge(argv=None):
    ap = _base("Merge the patches of one depth into the catalogue parquet.")
    ap.add_argument("--depth", help="depth key (default: the only one)")
    ap.add_argument("--nproc", type=int)
    ap.add_argument("--out")
    a = ap.parse_args(argv)
    from .merge import run_merge
    run_merge(load_config(a.config), a.depth, a.nproc, a.out)


STAGES = {"select-frames": main_select_frames, "fetch": main_fetch, "prep-frames": main_prep_frames,
          "patches": main_patches, "run-patch": main_run_patch, "queue": main_queue, "merge": main_merge}


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ("-h", "--help") or argv[0] not in STAGES:
        print(__doc__)
        sys.exit(0 if not argv or argv[0] in ("-h", "--help") else 2)
    STAGES[argv[0]](argv[1:])


if __name__ == "__main__":
    main()
