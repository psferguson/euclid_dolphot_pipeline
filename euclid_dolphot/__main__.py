"""Command line: ``python -m euclid_dolphot <stage> --config configs/<field>.yaml [options]``

Drivers:  new-field (write a config from a centre and size), run-field (run everything, restartable; --dry-run plans and
          estimates cost), status (progress, failures, fallbacks, CPU used), restage.
Products: science (recompute the science columns of a merged parquet), ast-setup (artificial-star lists for a few
          patches), compare-psfstars (pass-1 PSF-star lists of two runs, e.g. standard vs lean pass 1).
Stages (in pipeline order)
  select-frames  query ESA TAP for calibrated frames/mosaics around the field and write the frame tables
  fetch          download the frames of a frame set (or the mosaics) from the IRSA S3 bucket
  prep-frames    stage A: mask + split + calcsky into the chip pool
  patches        lay out the patches (patches.csv)
  run-patch      stage B for one patch (--depth, --band VISJ|H)
  select-mer     list the MER FINAL catalogue of every mosaic tile (S3 listing)
  queue          run every patch of every depth (VISJ then H)
  merge          merge the patches of one depth into the catalogue parquet

The same stages are installed as console scripts edv-<stage> (edv-select-frames, edv-fetch, edv-prep-frames,
edv-patches, edv-run-patch, edv-queue, edv-merge).
"""
import argparse
import os
import sys

from .config import load_config


def _base(desc):
    ap = argparse.ArgumentParser(description=desc)
    ap.add_argument("--config", required=True, help="field YAML config (see configs/)")
    return ap


def main_select_frames(argv=None):
    ap = _base("Query ESA TAP for the frames (and MER mosaics / catalogues) covering the field and write the tables.")
    ap.add_argument("--radius", type=float, help="cone radius [deg] for the TAP query (default: region radius + frame_select.pad_deg)")
    ap.add_argument("--out", help="output frames csv (default: the first frame set's frames_csv)")
    ap.add_argument("--footprints", help="also write footprints (file_name, observation_id, instrument_name, stc_s)")
    ap.add_argument("--mosaics", action="store_true", help="also write the wide-tiling VIS mosaic list to mosaics.csv")
    ap.add_argument("--mer", action="store_true", help="also list the MER FINAL catalogue of every mosaic tile (select-mer)")
    a = ap.parse_args(argv)
    from . import frames as F
    cfg = load_config(a.config)
    sel, rad = F.select_frame_table(cfg, a.radius)
    out = a.out or cfg.frame_sets[0].frames_csv
    os.makedirs(os.path.dirname(out), exist_ok=True)
    sel.to_csv(out, index=False)
    print(f"{len(sel)} frames selected (cone {rad:.2f} deg) -> {out}")
    print(sel.groupby(["instrument_name", "filter_name"]).agg(n=("file_name", "size"), nobs=("observation_id", "nunique"),
                                                           texp=("duration", "sum")))
    if a.footprints:
        sel[["file_name", "observation_id", "instrument_name", "stc_s"]].to_csv(a.footprints, index=False)
    if a.mosaics or a.mer:
        m = F.select_mosaic_table(cfg, rad)
        os.makedirs(os.path.dirname(cfg.mosaics_csv), exist_ok=True)
        m.to_csv(cfg.mosaics_csv, index=False)
        print(len(m), f"{cfg.mosaic_tiling}-tiling DR1_R2 VIS mosaics ->", cfg.mosaics_csv)
    if a.mer:
        _select_mer(cfg)


def _select_mer(cfg):
    import pandas as pd
    from . import frames as F
    m = pd.read_csv(cfg.mosaics_csv)
    k = F.list_mer_final(sorted(set(F.filter_tiling(m, cfg.mosaic_tiling).tile_index)))
    k.to_csv(cfg.mer_keys_csv, index=False)
    print(f"MER FINAL catalogues: {int(k.key.notna().sum())} of {len(k)} tiles listed -> {cfg.mer_keys_csv}")
    if k.key.isna().any():
        print("  no catalogue for tiles:", k.tile[k.key.isna()].tolist())


def main_select_mer(argv=None):
    ap = _base("List the MER FINAL catalogue (S3 listing) of every tile in the mosaics csv and write mer.keys_csv.")
    _select_mer(load_config(ap.parse_args(argv).config))


def main_fetch(argv=None):
    ap = _base("Download frames (a frame set), the VIS mosaics (--mosaics) or the MER catalogues (--mer) from IRSA S3.")
    ap.add_argument("--set", help="frame set name (default: first)")
    ap.add_argument("--mosaics", action="store_true", help="download the mosaics of the patch tiles (all listed tiles if there is no patches.csv)")
    ap.add_argument("--mer", action="store_true", help="download the MER FINAL catalogues of mer.keys_csv into the directory of mer.fits_glob")
    ap.add_argument("--depth", help="only the frames of this depth's observations")
    ap.add_argument("--jobs", type=int, default=6)
    a = ap.parse_args(argv)
    import pandas as pd
    from . import frames as F
    cfg = load_config(a.config)
    if a.mosaics:
        m = pd.read_csv(cfg.mosaics_csv)
        if os.path.exists(cfg.patches_csv):
            m = m[m.tile_index.isin(pd.read_csv(cfg.patches_csv).tile)]
        F.fetch(F.mosaic_keys(cfg, m), cfg.mosaic_dir, a.jobs)
        return
    if a.mer:
        if not cfg.mer_dir:
            raise SystemExit("config has no mer.fits_glob")
        k = pd.read_csv(cfg.mer_keys_csv).dropna(subset=["key"])
        F.fetch(k.key.tolist(), cfg.mer_dir, a.jobs)
        return
    fs = next(s for s in cfg.frame_sets if a.set in (None, s.name))
    fr = pd.read_csv(fs.frames_csv)
    if a.depth and cfg.depths[a.depth].observations is not None:
        fr = fr[fr.observation_id.isin(cfg.depths[a.depth].observations)]
    keys = fr.key.tolist() if "key" in fr else [F.frame_key(p, f) for p, f in zip(fr.file_path, fr.file_name)]
    F.fetch(keys, fs.raw_dir, a.jobs, fs.fetch_log)


def main_prep_frames(argv=None):
    ap = _base("Stage A: mask + split + calcsky every frame once into the chip pool.")
    ap.add_argument("--nproc", type=int, help="frames in parallel (default cores.prep_nproc)")
    ap.add_argument("--once", action="store_true", help="process what is there and exit (do not wait for downloads)")
    ap.add_argument("--depth", help="only the frames of this depth's observations")
    ap.add_argument("--frames-list", help="text file with the frame file names to process (streaming mode)")
    a = ap.parse_args(argv)
    from . import prep_frames
    from .frames import load_frames
    cfg = load_config(a.config)
    fr = None
    if a.frames_list:
        want = set(open(a.frames_list).read().split())
        fr = load_frames(cfg)
        fr = fr[fr.file_name.isin(want)]
    prep_frames.run(cfg, a.nproc, a.once, [a.depth] if a.depth else None, fr)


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
    ap.add_argument("--band", default="VISJ", help="role: VISJ or a forced role of cfg.bands (H, Y, ...)")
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
    ap.add_argument("--bands", help="comma-separated roles (default: all of cfg.bands, VISJ first)")
    ap.add_argument("--retry-gaveup", action="store_true", help="clear GAVEUP markers and retry those tasks from scratch")
    a = ap.parse_args(argv)
    from .queue import run_queue
    run_queue(load_config(a.config), a.jobs, a.threads, a.depths.split(",") if a.depths else None,
              tuple(a.bands.split(",")) if a.bands else None, retry_gaveup=a.retry_gaveup)


def main_merge(argv=None):
    ap = _base("Merge the patches of one depth into the catalogue parquet.")
    ap.add_argument("--depth", help="depth key (default: the only one)")
    ap.add_argument("--nproc", type=int)
    ap.add_argument("--out")
    a = ap.parse_args(argv)
    from .merge import run_merge
    run_merge(load_config(a.config), a.depth, a.nproc, a.out)


def main_restage(argv=None):
    ap = _base("Fetch + stage A exactly the frames the named patches need (e.g. for artificial-star tests after a chunked run).")
    ap.add_argument("--depth", required=True)
    ap.add_argument("--patches", nargs="+", required=True, help="patch names (t<tile>_<ix><iy>)")
    ap.add_argument("--bands", help="comma-separated roles (default: all)")
    a = ap.parse_args(argv)
    from .stream import restage
    restage(load_config(a.config), a.depth, a.patches, tuple(a.bands.split(",")) if a.bands else None)


def main_status(argv=None):
    ap = _base("Progress per depth and role (done / gave up / failed / to do), fallbacks, CPU used; writes failed_tasks.csv.")
    ap.add_argument("--depth")
    a = ap.parse_args(argv)
    from .driver import field_status
    field_status(load_config(a.config), [a.depth] if a.depth else None)


def main_science(argv=None):
    ap = argparse.ArgumentParser(description="Recompute the science columns (star_complete, sharp_zp, stars_v, magtot_*) "
                                             "of a merged catalogue parquet.")
    ap.add_argument("src")
    ap.add_argument("dst")
    ap.add_argument("--config", help="field config (uses its science: block)")
    ap.add_argument("--pass", dest="npass", type=int, choices=[1, 2], help="photometry pass if the file has no 'pass' column")
    a = ap.parse_args(argv)
    from .science import apply_to_parquet
    apply_to_parquet(a.src, a.dst, load_config(a.config).science if a.config else None, a.npass)


def main_ast_setup(argv=None):
    ap = _base("Write artificial-star lists and run_ast.sh for the AST patches (ast: block; nothing is run).")
    ap.add_argument("--depth")
    ap.add_argument("--patches", nargs="+", help="patch names (default: ast.patches or ast.n_patches spread over the field)")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args(argv)
    from .ast import setup
    setup(load_config(a.config), a.depth, a.patches, a.threads)


def main_compare_psfstars(argv=None):
    ap = argparse.ArgumentParser(description="Compare the pass-1 PSF-star lists (<name>_psfstars.coo) of two two-pass "
                                             "runs, patch by patch (e.g. standard vs lean pass 1).")
    ap.add_argument("dir_a", help="patches directory of run A (e.g. work/x_2pass/patches)")
    ap.add_argument("dir_b", help="patches directory of run B")
    ap.add_argument("--tol", type=float, default=0.5, help="match radius [reference pixels]")
    a = ap.parse_args(argv)
    from .psfstars import compare_dirs
    compare_dirs(a.dir_a, a.dir_b, a.tol)


def main_new_field(argv=None):
    from .new_field import main
    main(argv)


def main_run_field(argv=None):
    from .driver import main
    main(argv)


STAGES = {"status": main_status, "science": main_science, "ast-setup": main_ast_setup,
          "compare-psfstars": main_compare_psfstars, "select-mer": main_select_mer, "restage": main_restage, "new-field": main_new_field, "run-field": main_run_field,
          "select-frames": main_select_frames, "fetch": main_fetch, "prep-frames": main_prep_frames,
          "patches": main_patches, "run-patch": main_run_patch, "queue": main_queue, "merge": main_merge}


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ("-h", "--help") or argv[0] not in STAGES:
        print(__doc__)
        sys.exit(0 if not argv or argv[0] in ("-h", "--help") else 2)
    STAGES[argv[0]](argv[1:])


if __name__ == "__main__":
    main()
