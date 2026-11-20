# Pipeline

All commands take `--config configs/<field>.yaml` (every key: [../configs/README.md](../configs/README.md)). `edv-new-field`
writes a config from a centre and size and `edv-run-field` runs all stages below restartably (plan and volumes with
`--dry-run`; optional chunked streaming and HTCondor, see the config README). Paths in the config can point anywhere; the code has no field-specific
constants. Terms: a *frame* is a DR1 calibrated exposure (one VIS file holds 144 quadrants, one NISP file 16 detectors);
a *chip* is one quadrant or detector extracted by `splitgroups`; a *patch* is a 7.5' sky cell; a *depth* is a subset of
observation IDs processed as an independent run.

## 0. Frame selection and download (`edv select-frames`, `edv fetch`)

* **Frame table.** The ESA TAP service (`https://eas.esac.esa.int/tap-server/tap`, table `dr1.calibrated_frame`) lists every
  DR1 calibrated frame with `file_name, file_path, instrument_name, filter_name, observation_id, frame_seq, ra, dec,
  duration` and the footprint polygon `stc_s` (`Polygon J2000 ra dec ra dec ...`). `select-frames` queries frames whose
  centre is within the region radius plus 0.6 deg (`frame_select.pad_deg`) and keeps those whose footprint touches the
  region (disk: polygon vs disk; box: a 9 x 9 grid of box points inside the polygon, or a polygon vertex inside the box),
  then keeps `frame_select.observations` and `frame_select.filters` (default VIS, NIR_J, NIR_H; Y is never used).
  TAP returns `observation_id` as a string: it is converted to int. VIS files whose name contains `-2-0000000` are
  the 89.5 s short exposures; the others are 560 s. The result is the frame CSV of the config (a separate footprints file is
  optional; GOODS-S keeps `stc_s` in the frame CSV).
* **Mosaics.** `dr1.mosaic_product` with `product_type = 'DpdMerBksMosaic'`, `filter_name = 'VIS'`, `release_name =
  'DR1_R2'` gives the MER VIS background-subtracted mosaics (`--mosaics` writes `mosaics.csv`: `file_name, tile_index, ra,
  dec`; ra, dec are the tile TAN centre). Only release DR1_R2 and `mosaics.tiling` (default `wide`: tile_index 102xxxxxx, 32' tiles with 30' cores) are kept; the
  deep-field tiling (15' tiles, 101xxxxxx) is not supported by the patch layout (`NotImplementedError`).
* **MER catalogues.** `select-frames --mer` (or `edv select-mer`) lists `dr1/catalogs/MER_FINAL_CATALOG/<tile>/` in the S3
  index for every mosaic tile and writes `mer_keys.csv` (the FINAL-CAT .fits; the latest timestamp if there are several versions);
  `edv fetch --mer` downloads them into the directory of `mer.fits_glob` (~180 MB, 470 columns each).
* **Download.** Everything is public in the IRSA S3 bucket `https://nasa-irsa-euclid-dr1.s3.amazonaws.com/<key>` (no
  credentials). Keys: `dr1/VIS_QUAD/<obs>/EUC_VIS_SWL-DET-...fits`, `dr1/NIR/<obs>/EUC_NIR_W-CAL-IMAGE_{Y,J,H}-...fits`,
  `dr1/MER/<tile>/VIS/EUC_MER_BGSUB-MOSAIC-VIS_TILE...fits`, and the MER catalogues `dr1/catalogs/MER_FINAL_CATALOG/<tile>/EUC_MER_FINAL-CAT_TILE...fits`
  (list the bucket prefix to get the full file names). `edv fetch` (or
  `scripts/fetch_irsa.sh <outdir> <keys...>`) downloads with curl to `<file>.part` and renames when complete, and writes
  `ALLDONE` to the frame set's `fetch_log`, so stage A can run while the download is still going. `edv fetch` handles frames (`--depth D`: only that depth's observations), mosaics (`--mosaics`: the tiles that own patches
  when patches.csv exists) and MER catalogues (`--mer`).

Frames and MER products must be mutually consistent: MER mosaics of a field may be deeper than the single-visit frames
(GOODS-S is a deep field); see `docs/validation.md`.

## 1. Stage A: chip pool (`edv prep-frames`)

Per frame (frames in parallel: `cores.prep_nproc`; calcsky threads per frame: `cores.sky_threads`, or env `SKY_THREADS`):

1. copy the raw frame into `chips_dir` (the mask tools rewrite their input);
2. `vismask` or `nispmask` on the **whole** focal-plane file (DQ masking, TPV to SIP, pixel-area map, gain/readnoise/exposure
   cards; the PAM is indexed by detector so the file must not be trimmed first);
3. `splitgroups` (one FITS per chip); the masked file is deleted;
4. drop empty chips and chips whose centre is farther than `rmax_deg` from the field centre (this removes most of the 7 GB of
   a VIS frame);
5. `calcsky <chip> 10 25 2 2.25 2.0` on every kept chip, threaded. A failure is retried once; a chip that fails twice is
   dropped and listed in `<frame>.dropped.json`;
6. write `<frame>.chips.json` (chip name, size, corner RA/Dec of 4 corners): the done marker and the input to stage B.

A frame without marker is redone from a fresh copy. All filters and depths share the pool.

## 2. Patch layout (`edv patches`)

* MER tiles are 30' on a side and overlap. The field is covered by **patches of 7.5'**: the +-15' core of each tile is split
  4 x 4.
* **Owner rule** (`patches.owner`): a sky position belongs to the tile in whose tangent-plane frame it is most central
  (smallest `max(|dx|, |dy|)`), then to the patch of that tile's 4 x 4 grid. Every position has exactly one owner. The
  layout uses it to decide which patches exist; the merge uses it to keep each star in only one patch (margins are
  discarded).
* Region: a disk (random sample of 200000 points; with `require_vis_coverage` only points inside a VIS footprint count, so no
  empty patches) or an RA/Dec box (300 x 300 grid; `region_frac` is the owned fraction of the box).
* Output `patches.csv`: `tile, ix, iy, ra, dec, mosaic, [mosaic_key,] tile_ra, tile_dec, [region_frac,] r_deg, name`, sorted by
  distance from the field centre; `name = t<tile>_<ix><iy>`.

## 3. Stage B: VIS+J run per patch (`edv queue`, `edv run-patch NAME --depth D --band VISJ`)

For one patch and depth:

* **Frames/chips.** Frames of the depth's observations (filters `VIS`, `NIR_J`) whose footprint overlaps the *run box* (patch
  core 7.5' plus 0.4' margin on every side, times `frame_pad`) are needed; all must have a `chips.json` marker (otherwise the
  patch waits). Chips whose corner polygon overlaps the run box are symlinked into the patch directory.
  Image count + reference must not exceed `MAXNIMG`.
* **Reference image (`img0`).** A cutout of the patch's MER VIS mosaic of side `2*(3.75+margin)*60 + 20` arcsec, zero-filled where
  missing, then `euclidprocmosaic 1960 0 3.2 ref_vis.fits` (scale 1960 = 560 s x 3.5 e-/ADU, background 0, readnoise 3.2 e-;
  the MER mosaic is in ADU/s) and `calcsky`. It sets the pixel grid and WCS of the whole catalogue (0.1"/pix).
* **Parameters.** `tools.PARAM_LINES` (below) plus `Nimg`, `img0_file = ref_vis`, `imgN_file`.
* **Run.** `OMP_NUM_THREADS=<threads> dolphot <name>.phot -pdolphot.param`, with the patch directory as cwd.
  Residual images are deleted afterwards; PSF images are kept (`keep_psf`, default true). Output: `<name>.phot`, `<name>.phot.columns`, `.info`, log; marker `DONE`.

Directory per depth: `<work_dir>/patches/<name>/` (VIS+J) and `<work_dir>/patches_H/<name>/` (H).

### DOLPHOT parameters

Table 3 of arXiv:2611.10127 plus the manual's FitSky=2 recommendations. Do not change them without rerunning everything. The
glosses are short paraphrases; the definitions are in `dolphot.pdf` and `dolphotEuclid.pdf`.

| group | parameters | note |
|---|---|---|
| per-image defaults | `img_shift = 0 0`, `img_xform = 1 0 0` | initial shift and (scale, aspect, rotation) vs the reference; refined by the alignment |
| radii | `img_RAper = 3`, `img_RChi = 3`, `img_RPSF = 15`, `img_RSky = 15 35`, `img_RSky2 = 4 7`, `img_apsky = 20 35` | aperture, chi/sharp, PSF fit, sky annuli (pixels of each image) |
| alignment | `UseWCS = 2`, `Align = 2`, `Rotate = 1` | start from the image WCS, fit the transform to the reference, allow rotation |
| detection | `SigFind = 4.5`, `SigFindMult = 0.85`, `SigFinal = 5.0`, `SearchMode = 1`, `SecondPass = 1`, `Force1 = 0`, `MinSep = 1.5`, `RCombine = 1.5` | S/N thresholds for finding and for the final catalogue, minimum separation |
| fit | `MaxIT = 25`, `PSFPhot = 1`, `PSFPhotIt = 2`, `PosStep = 0.25`, `RCentroid = 1`, `NoiseMult = 0.125`, `FSat = 0.999` | PSF photometry, iterations, centroid, noise model, saturation |
| sky | `FitSky = 2`, `SkipSky = 2`, `SkySig = 2.25` | sky from the `calcsky` images (args `10 25 2 2.25 2.0`) |
| PSF residuals | `SigPSF = 5.0`, `PSFres = 1`, `PSFresSpatial = 1`, `PSFresKernel = blend` | empirical correction of the library PSFs |
| output | `ApCor = 1`, `CombineChi = 1`, `FlagMask = 4`, `NISPvega = 0` | aperture correction, combined chi, flag mask; **NISP in AB** |

"Single pass" means one `dolphot` run per patch; the paper's two-pass scheme (pick bona fide stars and feed them back as PSF
and alignment stars) is not used.

## 4. H forced pass (`--band H`, queued after the patch's VIS+J run)

* Reference: the same `ref_vis.fits` and sky (symlinked), so x, y are in the same frame.
* Source list: `<name>.xyt` with one line per VIS+J row, `ext chip x y type 99.0`, in the same order.
* Images: the depth's `NIR_H` chips overlapping the run box. Same parameters plus `xytfile = <name>.xyt`.
* With a warm start DOLPHOT does no search and keeps every input star in order, so row i of the H `.phot` is row i of the
  VIS+J `.phot`. `run` fails if the row counts differ and the merge asserts that x, y agree.
* A few minutes per patch (H chips only).

## 5. Merge (`edv merge --depth D`)

Per patch (parallel, `merge.nproc`), then once over the whole catalogue:

1. read `.phot` and `.columns`; RA/Dec from the reference WCS;
2. **owner cut**: keep rows whose owner (patches.owner) is this patch;
3. flags from `starcut` (below); H columns from the forced run;
4. **MER match**: nearest MER catalogue source within 0.2" (MER from `mer.parquet` if set, else the FINAL-CAT FITS tables
   `mer.fits_glob` of all tiles: memory-mapped, only the needed columns, rows within `rmax_deg + 0.3` of the centre; columns `RIGHT_ASCENSION, DECLINATION, OBJECT_ID, POINT_LIKE_PROB, SPURIOUS_FLAG,
   SEGMENTATION_AREA, FLUX_{VIS_TO_H,Y,J,H}_TEMPLFIT, GAL_EBV`); templfit magnitudes `-2.5 log10(flux) + 23.9`;
5. **ring excess** for `star_paper` rows with I < 90, on the patch's MER VIS mosaic: 23 x 23 pixel stamp (0.1" pixels); core =
   sum of r <= 2.5 px; ring = median of the 8 sector medians for 4 <= r <= 10 px (0.4-1.0"); `sig_ring = 1.2533 * sigma / sqrt(N_ring)`
   with sigma the robust MAD sigma of the cutout. Optionally (`merge.noise_match_sigma`) Gaussian noise is added to the cutout to
   raise sigma to the target, to degrade deep mosaics to wide-survey noise;
6. after all patches: `fpsf` = median(ring/core) of bright MER point sources (point-like probability > 0.9, 19.5 < I < 23);
   `ring_excess = (ring_med - fpsf * core_flux) / sig_ring`; `on_galaxy = ring_excess > 5` (`VETO_TH`);
7. SFD98 E(B-V) at each source (nearest pixel of the nside-2048 map) and `mag0_b = mag_b - R_b * ebv_sfd`.

Output: parquet (+ `_patch_stats.csv`) with a metadata block describing the cuts and the fitted `fpsf`.

### Star / galaxy flags (`starcut.py`)

| flag | definition (VIS_I quantities) |
|---|---|
| `star_paper` | type <= 2, abs(sharp) <= 0.2, round < 0.5, S/N >= 5 |
| `star_strict` | type <= 2, abs(sharp) <= 0.1, abs(round) < 0.3, crowd < 0.2, flag == 0, chi < 2, S/N >= 7 |
| `galaxy` | S/N >= 5 and (type 3 or 5, or sharp < -0.3) |

Faint field "stars" that pass `star_paper` have median sharp about -0.13 and are mostly compact galaxies;
the planned `pure` and `complete` selections (`classifiers.py`, `docs/validation.md`) replace these.

## 6. Catalogue columns

* **Global:** `id, patch, ra, dec, x, y, r_deg, chi, snr, sharp, round, crowd, type`
* **Per band b in {I, J, H}:** `mag_b, err_b, snr_b, sharp_b, round_b, crowd_b, chi_b, sky_b, flag_b`.
  `mag_I` is AB (DOLPHOT labels it VEGAMAG); 99 means not measured. (A `Y` set appears only if a NISP_Y run is added.)
* **Flags:** `star_paper, star_strict, galaxy`
* **MER:** `mer_object_id` (0 = none; real IDs are negative), `mer_sep_arcsec, mer_point_like_prob, mer_spurious_flag,
  mer_segmentation_area, mer_mag_{I,Y,J,H}_templfit, ebv` (MER GAL_EBV)
* **Veto:** `ring_med, core_flux, sig_ring, ring_excess, on_galaxy` (ring excess only computed for `star_paper` rows)
* **Extinction:** `ebv_sfd`, `mag0_{I,J,H}` (A = R * E(B-V)_SFD, R = I 1.83, Y 0.98, J 0.60, H 0.31)
* **Truth (added by the validation, GOODS-S only):** `truth_class, truth_source, truth_sep` and related (docs/validation.md)

## 6b. Large fields: chunked streaming and HTCondor

For fields that do not fit on disk (Eri V, 2 deg: 854 patches, 2 TB raw) `stream.enabled: true` (stream.py) stages one MER tile
(<= 16 patches) at a time: fetch + stage A of the frames it needs, run its patches, delete frames whose every task is done
(ledger `stream_ledger.csv`). Patch jobs can go to HTCondor (`scheduler.kind: condor`). Details and caveats in
[../configs/README.md](../configs/README.md) and [gotchas.md](gotchas.md).

## 7. Core budgeting

The machine is shared; always set `--jobs` and `--threads` explicitly. Cores used = `jobs x threads` for stage B (OpenMP), and
`prep_nproc x sky_threads` for stage A. If stage A and the queue run at the same time, add the two.

| field | stage A | stage B |
|---|---|---|
| eri6_1deg | 8 x 4 = 32 | 2 jobs x 32 threads = 64 (queue starts patches as their frames are ready) |
| goodss | 8 x 4 = 32 | 4 jobs x 24 threads = 96 (queue waits for stage A) |
| ecdfs, eri5_2deg (new configs) | 8 x 4 = 32 | 2 jobs x 16 threads = 32 |

## 8. Timings (Eri VI, one 128-core shared machine, 2026-11)

| step | time |
|---|---|
| stage A, per frame | about 2-3 h for 86 frames at 32 cores |
| VIS+J patch | 10-25 min on 24-32 threads (the Eri VI patch with 70 images and 21,671 sources: 670 s on 32 threads) |
| H forced patch | 3-5 min on 12 threads |
| 232 patches VIS+J | about 20 h with 2 jobs x 32 threads |
| selecting frames for one patch (first queue loop) | about 7 s per patch |
| `.phot` | about 20 MB per patch |

## Reproducing the production runs

Paths in the configs point at the existing data. With the `dolphot` env active:

```bash
edv patches     --config configs/goodss.yaml --out /tmp/goodss_patches.csv     # check against data/goodss/patches.csv
edv prep-frames --config configs/goodss.yaml --nproc 8
edv queue       --config configs/goodss.yaml --jobs 4 --threads 24
for d in A B C; do edv merge --config configs/goodss.yaml --depth $d --nproc 16; done

SKY_THREADS=4 edv prep-frames --config configs/eri6_1deg.yaml --nproc 8
edv queue       --config configs/eri6_1deg.yaml --jobs 2 --threads 32
edv merge       --config configs/eri6_1deg.yaml --nproc 64
```

Stop the queue with `touch <work_dir of the first depth>/STOP`; stop stage A by PID (docs/gotchas.md).
