# euclid_dolphot_pipeline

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
* New field in three commands: `edv-new-field`, `edv-run-field --dry-run`, `edv-run-field` (see below). Large areas
  (multi-deg2 strips along streams): see [Large-area workflow](#large-area-workflow-recommended).
* Written for astronomers who want to rerun it. Start with [INSTALL.md](INSTALL.md), then [docs/pipeline.md](docs/pipeline.md).
  Agents and new collaborators: read [AGENTS.md](AGENTS.md) first (working rules, what not to touch, how to report).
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
 -> ring-excess galaxy-light veto (on_galaxy) -> SFD98 E(B-V), mag0_*
 -> science columns: star_complete (sharp_zp-recentred for single pass), stars_v (MER PLP veto), magtot_* (eecorr)
 -> <field>_<depth>_dolphot.parquet  (+ pass column: 2 = two-pass, 1 = single pass / fallback)
        |
        +--> classifiers.classify(df, "pure"|"complete")      [GOODS-S fits, science.py]
        +--> truth matching and completeness / contamination   [validation, docs/validation.md]
        +--> depth.py: 5-sigma depth and fracdet maps          [partly implemented]
```

## Large-area workflow (recommended)

For areas of several deg2 (e.g. the 3.5 x 1 deg Eridanus tail strip, `configs/eri_gc_strip.yaml`):

1. **Region.** Describe the area exactly instead of a circumscribing disk: `region: {kind: strip, pa_deg, phi1, phi2}`
   (great-circle strip; or `endpoints` + `half_width_deg`) or `kind: polygon`. `edv-new-field --strip PA PHI1MIN PHI1MAX
   PHI2MIN PHI2MAX` writes such a config. Frame selection, the patch layout and stage A (chips farther than
   `region.chip_pad_deg` outside the strip are dropped) all follow the region.
2. **Pilot first.** Run a few dozen patches single and two pass (`configs/eri_gc_pilot*.yaml`) and decide the mode.
3. **Plan.** `edv-run-field --config C --dry-run --list-patches`: frames, GB, patches (phi1/phi2 for strips), disk, and a
   core-hour estimate for the configured mode (below). Nothing is written.
4. **Run streamed** (`stream: {enabled: true, max_raw_gb: ...}`) with `nohup`/`screen`; local or condor backend. Restartable:
   rerun the same command.
5. **Monitor.** `edv status --config C` (done / retrying / gave up per role, fallbacks, CPU used; writes
   `<work>/failed_tasks.csv`). A STOP file stops gracefully.
6. **Merge** is part of `run-field`; it writes the science columns. ASTs: `ast: {enabled: true}` keeps the frames of a few
   spread-out patches; `edv ast-setup` writes the fake lists and `run_ast.sh` after the run.

**Two pass, lean.** With `two_pass.enabled: true` (and no `pass1_from`) pass 1 runs inside the same patch task and produces
only what pass 2 consumes: the `ext chip x y` list of ~150 PSF/alignment stars (pass 2 re-derives PSF residuals, aperture
corrections and alignment itself; its param file differs from pass 1 only in psfstars/alignstars/psfoff). So there is no
pass-1 forced H, merge, classification, extinction or plots, its residual/PSF images are deleted at once, its `.phot` when the
patch is DONE, and in streaming mode the frames are fetched and prepped once for both passes (two separate runs would need
the chips twice). `two_pass.pass1_overrides: lean` additionally runs pass 1 with `SecondPass 0, PSFPhotIt 1, ApCor 0,
SigFind 10, SigFinal 10` (HANDOFF_pipeline_improvements.md section 1). That is **off by default** until
`configs/eri_gc_pilot_2pass_lean.yaml` + `edv compare-psfstars` show the same PSF-star lists (> 90 % overlap) and pass-2
photometry.

**Robustness.** Failed tasks are retried at once with a retry ladder (`retry:`): two-pass VIS+J falls back to single-pass
photometry for that patch (pass = 1; the Ret II pass-2 NaN crashes reproduced on plain retries, and Eri VI t102039200_20 was
back-filled this way by hand), then a 0.6' margin; single-pass VIS+J retries at 0.6' (the fix that worked for two NaN
crashes); forced passes drop images with < 50 matched alignment stars (hypothesis for the H segfaults). Sparse patches with
too few PSF stars also fall back to single pass instead of failing. Tasks whose ladder is used up get `GAVEUP` (their forced
roles too), do not pin frames in streaming mode, and are listed in `failed_tasks.csv`; `edv queue --retry-gaveup` retries them.
Every task writes `provenance.json` (pass, fallback, attempt, margin, images, CPU core-h, host, code version, param md5s).

**Science outputs** (science.py; reproduces the published Ret II columns): `star_complete` (GOODS-S complete classifier:
two-pass fit with its fixed sharp locus for pass-2 rows; single-pass fit recentred per patch on `sharp_zp` for pass-1 rows,
because the single-pass locus moves, e.g. Fornax 7 -0.00..0.15), `stars_v` (MER point-like veto: drop MER matches with
PLP <= 0.05), `star_complete_plp`, `stars_v_plp`, `star_strict`, and total-flux `magtot_*` / `mag0tot_*` = mag + (I -0.020,
J -0.050, H -0.068; Y: NaN, not measured). Recommended science range 24 < I < 25.5 (I < 25 with forced H).

**Bands.** `bands:` VISJ is the joint run; every other role is a forced warm-start pass at the VISJ positions. `H: [NIR_H,
NIR_Y]` runs H and Y as two forced passes (mag_Y etc.; add NIR_Y to `frame_select.filters`); `H: []` means no forced pass
(e.g. `VISJ: [VIS, NIR_J, NIR_H]`, `configs/eri_gc_pilot_jointvisjh.yaml`).

### Cost estimates

Evidence: Eridanus assessment (`eridanus_gc/dolphot_assessment/README.md`: ~9 core-h per patch = VIS+J 5.5-9 + H forced 1
+ stage A 0.6) and the queue logs (Eri VI single-pass VIS+J median 1165 s at 24 threads = 8.8 core-h; pass 2 1217 s at 12
threads = 4.2 core-h: DOLPHOT scales poorly with threads, so core-h falls with fewer threads per job). The `cost:` block
holds the defaults used by `--dry-run` (VIS+J 7.25, forced 1.0, prep 0.6 core-h; lean pass 1 = 0.4 of a VIS+J run, an
estimate to be replaced by the pilot benchmark).

| mode | core-h / patch | x single | Eridanus strip (273 patches, 3.5 deg2, 222 frames, 789 GB) |
|---|---|---|---|
| single pass | 8.9 | 1.00 | ~2.4k core-h |
| two pass, old route (single-pass run + `pass1_from` run) | ~17 | ~1.9 | ~4.6k, chips needed twice |
| two pass, pass 1 in the same task (default now) | 16.1 | 1.82 | ~4.4k |
| two pass, lean pass 1 (`pass1_overrides: lean`, estimate) | 11.8 | 1.33 | ~3.2k |

Patches per deg2: 68-74 for interior areas; 78 for the strip including partial edge patches (45 of 273 are < 50 % inside).
Eridanus pilot (0.4 deg disk): 46 patches, 57 frames (208 GB), ~410 core-h single pass, ~380 two pass (pass 1 linked),
~360 joint VIS+J+H.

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
euclid_dolphot/      config, tools, frames, prep_frames, patches, region, run_patch, queue, merge, ring, starcut, sfd,
                     science (+ data/: classifier fits, eecorr), classifiers, ast, depth (partly implemented),
                     __main__ (CLI), new_field, driver, stream, scheduler (field setup, run-field, chunked mode, local/condor)
tests/               pytest suite (see Testing)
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
| star classifiers `pure` / `complete` | done: GOODS-S fits (1 and 2 pass) in `science.py` / `classifiers.py`; `star_complete`, `stars_v`, `magtot_*` written by the merge |
| strip / polygon regions, lean two-pass, retries/fallbacks, provenance, `edv status`, AST setup | done (large-area-pipeline); unit-tested with a fake DOLPHOT; not yet run on real data |
| completeness and contamination tables, figures | TODO |
| depth and fracdet maps | partly: tangent-grid fracdet and 5-sigma-from-errors depth are implemented; HEALPix maps and artificial-star depth are stubs |
| diagnostics not ported | `galaxy_contam.py` (single-field ring-excess and MER-ellipse diagnostic), `eri6_1deg_plots.py` |

## Conventions

* Magnitudes are AB. DOLPHOT labels the VIS magnitude VEGAMAG but it is AB; NISP is AB because `NISPvega = 0`. 99 = not
  measured. `mag0_*` are dereddened with SFD98 E(B-V) and R = (I 1.83, Y 0.98, J 0.60, H 0.31).
* Positions: DOLPHOT x, y are on the reference (MER VIS mosaic cutout) pixel grid (0.1"/pix); RA/Dec are the reference
  WCS evaluated at 0-based pixel (x-0.5, y-0.5).

## What changed (large-area-pipeline, 2026-11-30)

* `region.py`: great-circle strip and polygon regions (layout, frame selection, stage-A chip filter, `edv-new-field --strip`).
* Two pass: pass 1 inside the task and lean by construction; optional `pass1_overrides` (lean preset, off by default);
  single-pass fallback for sparse or crashing patches; `pass` column in the catalogue.
* Retry ladders, GAVEUP markers, `failed_tasks.csv`, `edv status`, `provenance.json` per task; streaming clean-up treats
  given-up tasks as finished and keeps AST frames.
* Science columns in the merge (`science.py`, package data from the GOODS-S validation and eecorr); `edv science` for old files.
* Generic forced roles (several filters -> several forced passes, empty role -> none; optional Y).
* `--dry-run` cost estimate and `--list-patches`; `edv ast-setup`, `edv compare-psfstars`.
* Configs: `eri_gc_pilot`, `eri_gc_pilot_2pass`, `eri_gc_pilot_jointvisjh`, `eri_gc_pilot_2pass_lean`, `eri_gc_strip`.
* Behaviour changes for existing two-pass configs: a patch with too few PSF stars is now published as single pass (it used to
  fail; `two_pass.fallback_to_single_pass: false` restores that); failed tasks are retried automatically; the pass-1 `.phot`
  (or its symlink, with `pass1_from`) is removed from the pass-2 directory when the patch is DONE (`keep_pass1: true` keeps it).

## Testing

```bash
# the shared dolphot env has no pytest: make a throwaway venv on top of it (do not install into the shared env)
/astro/store/shiren/conda-envs/stream_team/envs/dolphot/bin/python -m venv --system-site-packages /tmp/$USER-edv-test
/tmp/$USER-edv-test/bin/pip install pytest
cd euclid_dolphot_pipeline && /tmp/$USER-edv-test/bin/python -m pytest            # ~20 s, no network/DOLPHOT/data
/tmp/$USER-edv-test/bin/python -m pytest -m integration                             # needs the project data tree
```

The suite (`tests/`, pytest config in `pyproject.toml`) uses tiny synthetic configs, `.phot` files and a fake `dolphot`
binary (`tests/conftest.py`) that can crash with SIGABRT/SIGSEGV on demand. Covered: config loading (env expansion, EDV_*
overrides, every shipped config), regions and patch layouts, frame selection, psfstars, lean pass 1 / pass-2 params,
retries and fallbacks, queue give-up and report, streaming restart (regression for 5e94954), merge forced-role and pass
columns, science columns, dry-run cost, AST patch choice. Not covered: anything that needs real DOLPHOT output or the
network (stage A tools, TAP/S3, reference-image preparation, ring veto on mosaics, SFD lookup, condor itself).
