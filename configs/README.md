# Field configs

One YAML file describes one field; the code has no field-specific constants. Existing configs: `goodss.yaml` (HST truth
field, three depths), `eri6_1deg.yaml` (1-degree radius, wide survey), `ecdfs.yaml` (Extended Chandra Deep Field South at
wide depth, two depths), `eri5_2deg.yaml` (2-degree radius around Eridanus V, chunked streaming).

## Quickstart (three commands)

```bash
edv-new-field --name myfield --ra 53.15 --dec -28.1 --box 1.2 1.1 --root /big/disk/euclid --depths-from-cover 2   # writes configs/myfield.yaml
edv-run-field --config configs/myfield.yaml --dry-run      # plan: frames, patches, GB to download, disk, cores
nohup edv-run-field --config configs/myfield.yaml --yes > myfield.out 2>&1 &    # for real; restartable, logs in <work>/<stage>.log
```

`edv-new-field` takes `--radius DEG` or `--box WIDTH_DEG HEIGHT_DEG` (sizes on the sky), `--root`, `--out` (config directory,
default `configs`), `--observations ...`, `--filters ...`, `--depths-from-cover N`. Without `--depths-from-cover` there is one
depth `all` containing every observation. With it the ESA TAP service is queried and N disjoint observation sets that each
cover >= 99 % of the region about once are written as depths `d1..dN` (greedy set cover on the VIS footprints; the observations
used by one set are excluded from the next; coverage and observations per point (10/50/90 %) are printed).
`edv-run-field` runs `select, patches, fetch, prep, queue, merge` (`--steps a,b` for a subset, `--depth D` for one depth,
`--chunked` for the streaming mode, `--yes` to skip the download confirmation). It is restartable: every stage skips finished
work (frame `*.chips.json` markers, `DONE` markers, existing files, an up-to-date parquet). Stages are the same commands as
`edv <stage>` / `edv-<stage>`.

## Paths

Every relative path is resolved against `root` (default: the directory the command is run from), `~` is expanded, absolute paths
are used as they are. `work` (the parent of `paths.chips_dir`) also receives the stage logs (`select.log`, `fetch.log`,
`prep.log`, `queue.log`, `merge_<depth>.log`, `stream.log`, `stream_ledger.csv`, `condor/`).

## Running on another machine

The shipped configs record gondor paths, but every machine-specific path can be overridden from the environment (no file
edits), and any YAML string may use `${VAR}` / `${VAR:-default}`:

| variable | overrides | notes |
|---|---|---|
| `EDV_ROOT` | `root` | where `data/`, `work/`, `results/` are created |
| `EDV_DOLPHOT_DIR` | `dolphot.dir` | DOLPHOT 3.1 + Euclid module install prefix (check `dolphot.maxnimg` matches the build) |
| `EDV_SFD_MAP` | `sfd.map` | copy `sfd98_ebv_equ_nest_n2048.fits` (200 MB) or make it with `scripts/build_sfd_map.py` |
| `EDV_SFD_PYTHON` | `sfd.python` | set to an empty string to use the current python (then `pip install healpy`) |

`eri6_1deg.yaml` describes the original gondor run (two download batches and a MER parquet from another project), so on a
machine with none of the data use `eri6_1deg_fresh.yaml`, which downloads everything itself. `eri5_2deg.yaml`,
`ecdfs.yaml` and configs from `edv-new-field` already start from nothing; only the environment variables are needed
(e.g. replace `eri6_1deg_fresh` by `eri5_2deg` below: 854 patches, ~2 TB downloaded, streamed 400 GB at a time).

```bash
export EDV_ROOT=/data/big/euclid_dolphot EDV_DOLPHOT_DIR=/path/to/dolphot3.1_n256 EDV_SFD_PYTHON=
mkdir -p $EDV_ROOT/maps && scp gondor:/astro/store/shire/pferguso/projects/euclid/dr1/maps/sfd98_ebv_equ_nest_n2048.fits $EDV_ROOT/maps/
edv-run-field --config configs/eri6_1deg_fresh.yaml --dry-run
nohup edv-run-field --config configs/eri6_1deg_fresh.yaml --yes > eri6.out 2>&1 &
```

## Concepts

* **Depth** = a subset of observation ids processed as one independent run (own work directory, own patch outputs, own merged
  catalogue). Depths share the downloaded frames, the chip pool (stage A runs once per frame) and the patch layout. Use them for
  disjoint wide-depth realisations of the same sky (ECDFS `w1`, `w2`) or for nested depths (GOODS-S `A`, `B`, `C`).
  `observations: null` means every frame of the frame sets.
* **Frame set** = one batch of frames with its own raw directory, frames csv and fetch log (e.g. VIS+J in one directory and H in
  another). Most fields have one set, `all`. Stage A and stage B read all sets; `edv fetch --set NAME` downloads one.
* **Wide vs deep tiling.** DR1 has two MER tilings. Wide-survey tiles (`tile_index` 102xxxxxx) are 32' on a side with a 30' core;
  the patch layout (4 x 4 patches of 7.5' per core, owner rule) assumes them. Deep-field tiles (101xxxxxx) are 15': not supported
  (`mosaics.tiling: deep` raises `NotImplementedError`). Mosaics are always taken from release `DR1_R2`. A deep field observed with
  the wide tiling (GOODS-S) is fine.
* **Core budget.** Stage A uses `prep_nproc x sky_threads` cores; stage B uses `jobs x threads` (local scheduler). If prep and the
  queue overlap (`queue.wait_for_stage_a: false`) add them; with `true` the queue waits for all of stage A. Always set them
  explicitly: the machine is shared.
* **Chunked streaming** (`stream:`) processes a big field one MER tile at a time and deletes frames when their last patch is done.
  **Scheduler** (`scheduler:`) chooses where the patch jobs run: local subprocesses or HTCondor.

## Reference of every key

| key | type, default | meaning | used by |
|---|---|---|---|
| `name` | str, required | field name (output file names, logs) | all |
| `root` | path, cwd | base for relative paths | all |
| `centre.ra`, `centre.dec` | deg, required | field centre: patch ordering (nearest first), `r_deg`, stage-A radius, disk region, TAP cone | select, prep, patches, merge |
| `rmax_deg` | deg, required | stage A drops chips whose centre is farther than this from the centre (region radius or half-diagonal + 0.12); also limits the MER rows kept by the merge (+0.3) | prep, merge |
| `region.kind` | `disk` or `box`, required | shape of the sky region that is covered by patches | select, patches |
| `region.radius_deg`, `n_sample`, `seed` | disk: deg; 200000; 1 | disk radius and the random sample (n points) used to find the owning patches | patches |
| `region.require_vis_coverage` | bool, false | disk only: ignore sample points outside every VIS footprint (no patches without data) | patches |
| `region.ra`, `region.dec`, `region.grid` | box: [min, max] deg; grid 300 | box limits and the grid x grid sample; `region_frac` in patches.csv = fraction of the box owned by a patch | select, patches |
| `region.pa_deg`, `phi1`, `phi2`, `centre` | strip: deg | great-circle strip: +phi1 along PA (E of N) at `centre` (default: the config centre), ranges [min, max]; or `endpoints: [[ra,dec],[ra,dec]]` + `half_width_deg` (region.py) | select, patches, prep |
| `region.vertices` | polygon: [[ra, dec], ...] | sky polygon (gnomonic about the centre) | select, patches, prep |
| `region.step_arcmin` | strip/polygon: 0.5 | sampling grid for the patch layout (`region_frac` as for a box); `require_vis_coverage` as for a disk | patches |
| `region.chip_pad_deg` | strip/polygon: 0.25 | stage A drops chips whose centre is farther than this outside the region (in addition to `rmax_deg`) | prep |
| `paths.chips_dir` | path, required | shared chip pool (stage A output) | prep, queue, stream |
| `paths.patches_csv` | path, required | patch table | patches, queue, merge |
| `paths.results_dir` | path, required | merged catalogues (`<field>_<depth>_dolphot.parquet`) | merge |
| `frame_sets[].name, raw_dir, frames_csv` | required | name, download directory, frame table (`file_name, filter_name, observation_id, stc_s`, `key` or `file_path` for fetching) | select, fetch, prep, queue |
| `frame_sets[].footprints_csv` | path, none | separate `file_name, stc_s` table if the frames csv has none | prep, queue |
| `frame_sets[].fetch_log` | path, none | fetch appends `done <file>`, finally `ALLDONE`; stage A waits for ALLDONE | fetch, prep |
| `frame_select.pad_deg` | deg, 0.6 | disk: TAP cone = region radius + pad (frames are ~0.7 deg wide) | select |
| `frame_select.radius_deg` | deg, 0.6 | box: TAP cone radius around the centre (>= half-diagonal + 0.5) | select |
| `frame_select.observations` | list of ids, all | keep only these `observation_id` | select |
| `frame_select.filters` | list, `[VIS, NIR_J, NIR_H]` | `filter_name` values to keep (NIR_Y is never used) | select |
| `mosaics.dir` | path, required | MER VIS BGSUB mosaics (1.5 GB per tile) | fetch, queue, merge |
| `mosaics.csv` | path, required | tile table `file_name, tile_index, ra, dec` (TAP `ra, dec` of a mosaic = the tile centre = CRVAL; verified on GOODS-S) | select, patches, merge |
| `mosaics.tiling` | `wide`/`deep`/`any`, `wide` | which tiling to keep (see above); `any` does not filter and must not mix tilings | select, patches |
| `mosaics.s3_key_template` | str, none | S3 key of a mosaic, `{tile}` `{file}`; default `dr1/MER/{tile}/VIS/{file}` | patches, fetch |
| `mer.fits_glob` | glob, none | MER FINAL catalogues of all tiles; `edv fetch --mer` downloads into its directory | fetch, merge |
| `mer.parquet` | path, none | alternative: one parquet with the MER columns; takes precedence over `fits_glob` | merge |
| `mer.keys_csv` | path, `<mosaics dir>/../mer_keys.csv` | S3 keys of the FINAL catalogues, written by `select-mer` (latest timestamp per tile) | select, fetch, merge |
| `depths.<d>.observations` | list or null | observation ids of the depth (null = all frames) | queue, merge, fetch/prep `--depth` |
| `depths.<d>.work_dir` | path, required | `patches/<name>` (VIS+J) and `patches_H/<name>` (H) per patch; `STOP` file of the first depth stops the queue | queue, merge |
| `depths.<d>.out` | path, `<results_dir>/<field>_<d>_dolphot.parquet` | merged catalogue | merge |
| `bands` | dict, `{VISJ: [VIS, NIR_J], H: [NIR_H]}` | VISJ = joint run; every other role = forced warm-start pass (H in `patches_H/`, role R in `patches_R/`). A role with several filters becomes one forced pass per filter (`H: [NIR_H, NIR_Y]` -> H and Y); `H: []` = no forced pass. Every filter must be in `frame_select.filters` | queue, merge |
| `dolphot.dir` | path | DOLPHOT install prefix (`<dir>/bin` first on PATH) | prep, queue |
| `dolphot.maxnimg` | int, 128 | MAXNIMG of that build (a patch needs chips + 1 <= MAXNIMG) | queue |
| `margin_arcmin` | float, 0.4 | margin around the 7.5' core in the run box | queue |
| `margin_overrides` | `{patch: arcmin}` | per-patch margin (e.g. a patch that crashes at 0.4') | queue |
| `frame_pad` | `{VISJ: 1.0, H: 1.2}` | frame footprints are tested against (core + margin) x pad | queue |
| `ref` | `{scale: 1960, bkg: 0, rn: 3.2}` | `euclidprocmosaic` arguments for the reference image | queue |
| `keep_psf` | bool, true | keep `<name>.phot.<i>.psf.fits` (FakeStars re-reads them; see docs/gotchas.md); `*.res.fits` are always deleted | queue |
| `cores.prep_nproc`, `sky_threads` | int, 8 / 8 | frames in parallel in stage A and calcsky threads each | prep |
| `cores.jobs`, `threads` | int, 2 / 32 | patch jobs in parallel and OpenMP threads each | queue |
| `queue.wait_for_stage_a` | bool, false | start no patch until all frames are prepped | queue |
| `merge.nproc` | int, 16 | worker processes | merge |
| `merge.noise_match_sigma` | float or null | add noise to the mosaic cutout up to this robust sigma (degrade deep mosaics to the wide-survey noise) | merge |
| `sfd.map`, `sfd.python` | path | SFD98 nside-2048 map and a python with healpy | merge |
| `tap.url` | URL, ESA TAP | TAP service | select |
| `two_pass.enabled` | bool, false | two-pass VIS+J (pass 1 in the same task; only its PSF-star list is used) | queue |
| `two_pass.pass1_from` | path, none | reuse an existing single-pass run as pass 1 (symlinks; image lists checked); the task waits for that patch's DONE | queue |
| `two_pass.pass1_overrides` | `lean` or dict, none | DOLPHOT parameters for pass 1 only (`lean` = SecondPass 0, PSFPhotIt 1, ApCor 0, SigFind 10, SigFinal 10); not with `pass1_from` | queue |
| `two_pass.nmin, snr_band, sharp_min, sharp_max, crowd, min_stars, last_resort_snr` | 150, 10, -0.04, 0.3, 0.5, 10, 15 | PSF-star selection (psfstars.py); the S/N 15 step only when < min_stars survive S/N 25 (null disables) | queue |
| `two_pass.fallback_to_single_pass` | bool, true | too few PSF stars: publish single-pass photometry for the patch (pass = 1) instead of failing | queue |
| `two_pass.keep_pass1` | bool, false | keep `<name>_p1.phot*` after DONE | queue |
| `retry.VISJ`, `retry.VISJ_two_pass`, `retry.forced`, `retry.<role>` | lists of steps (config.DEFAULT_RETRY) | steps for attempts 1, 2, ...: `margin_arcmin`, `single_pass`, `min_matched`, `overrides` | queue |
| `forced_overrides` | dict `{role \| all: {param: value}}`, none | DOLPHOT parameters for the forced warm-start passes only (VISJ is never touched; a role entry wins over `all`; recorded as `forced_overrides` in provenance.json). E.g. `{H: {SigFinal: 0.01}}`: in a warm start DOLPHOT blanks every output row with flux < SigFinal x error (mag 99.999), so the default 5.0 loses all forced values below S/N 5. Changing it does not invalidate DONE patches: use a new role name (e.g. `Hlow: [NIR_H]`, patches_Hlow/) or rerun. See eri_gc_pilot_hlowsig.yaml | queue |
| `science.*` | enabled true, recentre_single_pass true, sharp_zp_min_stars 15, sharp_zp_mag [19, 23.5], sharp_zp_plp 0.9, mer_veto_plp 0.05, mer_add_plp 0.25, fit_1pass/fit_2pass/eecorr (paths, default package data) | science columns written by the merge (science.py) | merge |
| `ast.*` | enabled false, patches [], n_patches 3, nfake 10000, chunk 1000, imag [20, 28.5], colour [-0.5, 1.5], seed 1, keep_frames true | artificial-star patches (ast.py, `edv ast-setup`); streaming keeps their frames | stream, ast-setup |
| `cost.*` | visj_core_h 7.25, forced_core_h 1.0, prep_core_h 0.6, pass1_lean_frac 0.4 | cost model of `--dry-run` | run-field |
| `stream.*` | see below | chunked streaming | edv-run-field |
| `scheduler.*` | see below | patch job backend | queue, stream |

### `stream:` (chunked mode)

`edv-run-field` uses it when `stream.enabled: true` or `--chunked`; fetch, prep and queue are then replaced by a loop over
chunks (stream.py): stage in the chunk's frames (fetch + stage A), run its patches, delete frames whose every task is done.

| key | default | meaning |
|---|---|---|
| `enabled` | false | use the streaming loop |
| `chunk` | `tile` | `tile` = the up-to-16 patches of one MER tile (tiles visited by a nearest-neighbour walk from the centre so neighbouring chunks share frames) or an integer number of patches |
| `max_raw_gb` | none | disk budget for raw + chip files (estimate: VIS 7.3 GB, NISP 0.8 GB per frame, each for raw and chips). Staging of the next chunk waits until frames can be deleted; if one chunk alone exceeds it the run proceeds and logs a warning |
| `lookahead` | 1 | chunks staged (fetch + stage A) while the current chunk runs; 0 = sequential. Stage A cores add to the queue cores |
| `delete_raw_after_prep` | true | delete the raw file right after stage A (not needed afterwards; halves the disk use). false = keep it until the frame's last task is done |
| `gc_gaveup` | true | tasks that gave up (retries used up) count as finished for the clean-up, so they do not pin their frames |
| `delete_mosaics` | false | true: save each patch's merge ring/core stamps (`<name>.ring.npz`) after its VIS+J run and delete a tile's mosaic when all its patches have them. Default keeps all mosaics (66 tiles x 1.5 GB ~ 100 GB) |

`stream_ledger.csv` (work dir): `frame, gb, n_patches_needing, n_done, state, n_downloads` (needing/done count tasks = depth x
patch x band; state pending | fetched | prepped | deleted). Deleted frames leave a tiny `<frame>.gc` marker in the chip pool. The
disk is the truth, so the driver can be killed and restarted. Patch outputs (`.phot`, `.info`, `.apcor`, `.psfs`, `.columns`,
`.psf.fits`, `ref_vis*`, `dolphot.param`, logs, `DONE`) are kept; the chip symlinks in the patch directories dangle (the merge does
not use them). **Artificial-star tests need the images again**: `edv-restage --config X --depth D --patches t..._01 t..._02`
fetches and preps exactly the frames those patches need and keeps them.

### `scheduler:`

| key | default | meaning |
|---|---|---|
| `kind` | `local` | `local` = subprocesses on this machine (`cores.jobs` x `cores.threads`); `condor` = HTCondor |
| `submit_cmd` | `condor_submit` | the submit program (`csub` or another site wrapper) |
| `submit_template` | `"{cmd} {submit_file}"` | how it is called; change for a wrapper with another syntax, e.g. `"{cmd} -f {submit_file}"` |
| `request_cpus` | `cores.threads` | CPUs per job (also `--threads` of the patch run) |
| `request_memory` | `32GB` | memory per job |
| `env_setup` | none | shell line run before python in the job (e.g. `source .../conda.sh; conda activate dolphot`); default: the python that started the driver |
| `extra` | `{}` | more submit-file commands, e.g. `{"+JobFlavour": '"longlunch"', "accounting_group": "x"}` |

Condor: one submit file per batch (`<work>/condor/submit_NNNN.sub`, wrapper `run_patch.sh`, one `queue 1` per patch and band) on a
shared filesystem (no file transfer, `getenv = True`, `initialdir`, `output/error/log` per patch directory). The wrapper writes
`<patch dir>/FAILED` if `run-patch` exits non-zero. The driver (run it with `nohup` on the submit node) keeps doing the
downloads, stage A and clean-up, submits the runnable tasks (VIS+J first; H when its VIS+J is DONE), and polls `DONE`/`FAILED`
markers every 30 s (it does not call `condor_q`, so any submit wrapper works). Frames are deleted only after their tasks are DONE.

## Annotated example (ecdfs.yaml, shortened)

```yaml
name: ecdfs
root: /astro/store/shire/pferguso/projects/euclid/dr1/dolphot   # relative paths below start here
centre: {ra: 53.1515, dec: -28.109}
rmax_deg: 1.05                       # box half-diagonal 0.83 + margin
region: {kind: box, ra: [52.476, 53.827], dec: [-28.690, -27.528], grid: 400}
paths: {chips_dir: work/ecdfs/chips, patches_csv: data/ecdfs/patches.csv, results_dir: results/ecdfs}
frame_sets:
  - {name: all, raw_dir: data/ecdfs/raw, frames_csv: data/ecdfs/frames_ecdfs.csv, fetch_log: data/ecdfs/fetch.log}
frame_select:
  radius_deg: 1.4
  observations: [3025, 3043, ...]    # the union of the depths
  filters: [VIS, NIR_J, NIR_H]
mosaics: {dir: data/ecdfs/mosaic, csv: data/ecdfs/mosaics_query.csv, tiling: wide}
mer: {fits_glob: data/ecdfs/mer/EUC_MER_FINAL-CAT_*.fits}
depths:                              # two disjoint single-coverage realisations of the same sky
  w1: {observations: [3025, 3043, 3026, 3029, 3024, 3020], work_dir: work/ecdfs_w1}
  w2: {observations: [3048, 3030, 3047, 3044, 3049, 3053], work_dir: work/ecdfs_w2}
dolphot: {dir: /.../dolphot3.1_n256, maxnimg: 256}
keep_psf: true
cores: {prep_nproc: 8, sky_threads: 4, jobs: 2, threads: 16}     # stage A 32 cores, stage B 32 cores
```

MER FINAL catalogues are listed from the S3 index (`edv select-mer`, also done by `select-frames --mer` and the driver) and
downloaded with `edv fetch --mer`. The merge reads only the needed columns of each file (memory-mapped) and only rows within
`rmax_deg + 0.3` of the centre, so many tiles (66 for Eri V) are fine; it prints a warning if listed catalogues are missing.
