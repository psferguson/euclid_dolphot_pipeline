# euclid_dolphot_validation

PSF photometry of Euclid DR1 calibrated frames with **DOLPHOT 3.1 + the Euclid module**, from raw IRSA frames to a merged
stellar catalogue with star/galaxy selections, plus the validation of those selections against HST truth in GOODS-S and
the construction of depth and fraction-detected maps.

* Bands: **VIS (I_E) and NISP J fitted jointly**; **H forced** at the VIS+J positions (warm start), so H rows line up
  one-to-one with the VIS+J rows. Single-frame (non-stacked) photometry: every VIS quadrant and NISP detector image is
  a DOLPHOT input image, aligned to a cutout of the MER VIS mosaic.
* One code path, configured per field (`configs/*.yaml`, every key documented in [configs/README.md](configs/README.md)).
  Two configs reproduce the production runs: `eri6_1deg` (1-degree radius around the dwarf galaxy Eridanus VI, wide survey) and
  `goodss` (GOODS-S / Euclid Deep Field Fornax, three depths, used for validation); `ecdfs` (Extended CDFS at wide depth, two
  disjoint depths) and `eri5_2deg` (2-degree radius around Eridanus V, chunked streaming) are new.
* New field in three commands: `edv-new-field`, `edv-run-field --dry-run`, `edv-run-field` (see below).
* Written for astronomers who want to rerun it. Start with [INSTALL.md](INSTALL.md), then [docs/pipeline.md](docs/pipeline.md).
  Read [docs/gotchas.md](docs/gotchas.md) before running anything large.

## Pipeline

```
 ESA TAP (dr1.calibrated_frame, mosaic_product)           edv-select-frames
        |  frame table + footprints (stc_s)
        v
 IRSA S3 bucket  --curl-->  raw frames  (VIS 7.3 GB, NISP 0.8 GB each) + MER VIS mosaics + MER catalogues   edv-fetch
        |
        v   STAGE A  (once per frame, shared by all patches and depths)                          edv-prep-frames
 vismask / nispmask -> splitgroups -> drop chips > RMAX from the centre -> calcsky 10 25 2 2.25 2.0 -> <frame>.chips.json
        |  chip pool (VIS quadrants, NISP detectors)
        v
 patch layout: 7.5' patches, 4x4 per 30' MER tile core; owner() = min-Chebyshev rule      edv-patches
        |  patches.csv
        v   STAGE B  (per patch, per depth = subset of observations)                      edv-queue / edv-run-patch
 VIS+J joint run:  reference = MER VIS mosaic cutout -> euclidprocmosaic 1960 0 3.2 -> calcsky;  dolphot  (OpenMP)
        |  <patch>.phot
        v
 H forced run:  xytfile = VIS+J positions, same reference, H chips only   (row i of H = row i of VIS+J)
        |
        v   MERGE (per depth)                                                              edv-merge
 owner cut (each star kept once) -> star_paper / star_strict / galaxy flags -> MER match (0.2") -> H columns
 -> ring-excess galaxy-light veto (on_galaxy) -> SFD98 E(B-V), mag0_*  -> <field>_<depth>_dolphot.parquet
        |
        +--> classifiers.classify(df, "pure"|"complete")      [TODO: from GOODS-S validation]
        +--> truth matching and completeness / contamination   [validation, docs/validation.md]
        +--> depth.py: 5-sigma depth and fracdet maps          [partly implemented]
```

## Quickstart

Any new field (centre + size), restartable, with a plan and download estimate first (details: [configs/README.md](configs/README.md)):

```bash
edv-new-field --name myfield --ra 53.15 --dec -28.1 --box 1.2 1.1 --depths-from-cover 2     # or --radius 1.0
edv-run-field --config configs/myfield.yaml --dry-run
nohup edv-run-field --config configs/myfield.yaml --yes > myfield.out 2>&1 &      # add --chunked for big fields
```

Stage by stage:

```bash
# 1. install DOLPHOT (INSTALL.md) and the python env
conda env create -f environment.yml && conda activate dolphot

# 2. copy and edit a field config (paths, centre, depths, DOLPHOT dir, core budget)
cp configs/goodss.yaml configs/myfield.yaml

# 3. run everything (select -> fetch -> prep -> patches -> queue -> merge; restartable):
edv run-field --config configs/myfield.yaml --dry-run && edv run-field --config configs/myfield.yaml --yes
#    or the stages one by one (nothing has to exist beforehand: each stage writes what the next reads):
edv select-frames --config configs/myfield.yaml --mosaics --mer             # WRITES the frame/mosaic/MER tables (pyvo, network)
edv fetch         --config configs/myfield.yaml                              # download frames; --mosaics for the mosaics
edv prep-frames   --config configs/myfield.yaml                              # stage A
edv patches       --config configs/myfield.yaml                              # patch layout
edv queue         --config configs/myfield.yaml --jobs 4 --threads 24        # stage B: VIS+J then H, all patches/depths
edv merge         --config configs/myfield.yaml --depth A                    # catalogue
```

`edv <stage>` is the same as `python -m euclid_dolphot <stage>` and the `edv-<stage>` console scripts. Everything is
restartable: stage A uses `<frame>.chips.json` markers, stage B uses `DONE` files, and a `STOP` file in the work dir stops
the queue gracefully. The commands that were run for the two production fields are listed in
[docs/pipeline.md](docs/pipeline.md#reproducing-the-production-runs).

## Layout

```
README.md  INSTALL.md  environment.yml  pyproject.toml
configs/             README.md (all keys), eri6_1deg, goodss, ecdfs, eri5_2deg .yaml
euclid_dolphot/      config, tools, frames, prep_frames, patches, run_patch, queue, merge, ring, starcut, sfd,
                     classifiers (placeholder), depth (partly implemented), __main__ (CLI),
                     new_field, driver, stream, scheduler (field setup, run-field, chunked mode, local/condor)
dolphot_patch/       Makefile.diff, powell.diff, install_dolphot.sh
scripts/             fetch_irsa.sh, sfd_lookup.py, build_sfd_map.py
docs/                pipeline.md, gotchas.md, validation.md
figures/             (validation figures to come)
```

## Status

| item | status |
|---|---|
| DOLPHOT 3.1 + Euclid build, patches, install script | done (script not run end to end; patches checked to reproduce the production source) |
| frame selection (TAP) and download | done; `select-frames` is a generalisation of the production `select_frames.py`, tested only for the TAP query syntax |
| stage A, patch layout, stage B (VIS+J, H), queue, merge | done (ported from the production scripts; patch layouts verified identical) |
| `edv-new-field`, `edv-run-field` (plan, restartable run), wide-tiling filter, MER FINAL listing/fetch, `keep_psf` | done; TAP/S3 steps, plan and layouts tested on ECDFS and Eri V (docs/pipeline.md); no real download or DOLPHOT run yet |
| chunked streaming (`stream:`), condor backend (`scheduler:`), `edv-restage` | done; tested with a faked fetch/prep/queue and a fake submit command (no real condor, no real data) |
| ECDFS (2 depths, 104 patches) and Eri V 2-degree (854 patches) configs | configs and layouts verified; runs not started |
| Eri VI 1-degree run (232 patches) | running on the production machine with the original scripts |
| GOODS-S run (depths A, B, C) | production scripts; merge and HST truth matching exist outside this repo (see docs/validation.md) |
| GOODS-S truth table and matching (`goodss_truth.py`, `goodss_match_truth.py`) | TODO: port into the package (truth/ module) |
| star classifiers `pure` / `complete` | TODO: `classifiers.py` is a placeholder (docs/validation.md) |
| completeness and contamination tables, figures | TODO |
| depth and fracdet maps | partly: tangent-grid fracdet and 5-sigma-from-errors depth are implemented; HEALPix maps and artificial-star depth are stubs |
| diagnostics not ported | `galaxy_contam.py` (single-field ring-excess and MER-ellipse diagnostic), `eri6_1deg_plots.py` |

## Conventions

* Magnitudes are AB. DOLPHOT labels the VIS magnitude VEGAMAG but it is AB; NISP is AB because `NISPvega = 0`. 99 = not
  measured. `mag0_*` are dereddened with SFD98 E(B-V) and R = (I 1.83, Y 0.98, J 0.60, H 0.31).
* Positions: DOLPHOT x, y are on the reference (MER VIS mosaic cutout) pixel grid (0.1"/pix); RA/Dec are the reference
  WCS evaluated at 0-based pixel (x-0.5, y-0.5).
