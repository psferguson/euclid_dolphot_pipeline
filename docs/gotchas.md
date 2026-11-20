# Gotchas

Things that cost time in the production runs. Most are already handled in the code; they are listed so you do not undo
the handling.

## DOLPHOT

* **Long paths segfault.** DOLPHOT tools use fixed-size file-name buffers; `calcsky` dies at about 150 characters, and
  the other tools should be assumed to have similar limits. Always run a tool with `cwd` set to the file's directory and pass **bare
  file names** (`tools.run(cmd, cwd=...)`). This is why patch directories contain symlinks and the parameter file lists
  chip names without paths. Only `argv[0]` (the `dolphot` binary) may be an absolute path. Keep work directories short if you
  can; never pass absolute paths to a DOLPHOT tool.
* **`MAXNIMG`.** The image limit is compiled in (default 100). A patch needs chips + 1 reference image. Eri VI patches reach
  102 images, hence 128; GOODS-S depth B and C exceed 127 and use a 256 build. `PatchRunner.chips_for` refuses patches above
  `maxnimg - 1` (set `dolphot.maxnimg` to what you built). Lower options: drop the 89.5 s VIS short exposures (`-2-0000000`
  files) or use smaller patches, and say so.
* **`powell()` ITMAX.** The reference-image WCS fit calls Numerical Recipes `powell()`, which aborts the run at 10000
  iterations. About 10 % of Eri VI patches died there. `dolphot_patch/powell.diff` makes that call keep its fit. If you
  see `powell exceeding maximum iterations` in a patch log, the binary is unpatched.
* **`BASEDIR` is compiled in.** The install tree cannot be moved or copied; PSFs are read from `<BASEDIR>/euclid/data`.
  Rebuild in place (`install_dolphot.sh` does).
* **NaN crash in one Eri VI patch.** `t102037375_00` crashed with NaNs at the 0.4' margin and was rerun with another
  margin. Use `margin_overrides` in the config for such patches (the value used in production was an environment override
  that is not recorded in the scripts).
* **VIS "VEGAMAG" is AB.** DOLPHOT labels the VIS magnitude column `VEGAMAG` (the merge accepts `AB|VEGA`); the zero point
  is AB. NISP is AB because `NISPvega = 0`. DOLPHOT's VIS encircled-energy handling should be checked against MER
  (an offset of about -0.1 mag vs MER in the very first AM-1 test, probably the missing VIS encircled-energy term).
* **`calcsky` failures.** It occasionally fails on a chip; stage A retries once and drops the chip (listed in
  `<frame>.dropped.json`). Check `grep WARNING prep_frames.log`.

## Frames and pool

* **Interrupted prep.** Stage A redoes a frame from a fresh copy of the raw file when its `.chips.json` marker is missing
  (an interrupted run may have deleted chips). Do not delete raw frames until stage A is finished for all of them.
* **`chip_overlaps` history.** The first version tested only the box corners against the chip and so dropped chips lying
  entirely inside the box. The current test also samples a 15 x 15 grid of chip pixels. Patch-level overlap uses
  `run_patch.box_overlap` (sampled, bilinear polygon). Both are sampled tests, not exact geometry.
* **Footprints are for the frame, not the chip.** `frames_needed` picks frames by footprint; the chips are then picked from
  the `.chips.json` corners. `frame_pad` (1.0 for VIS+J in Eri VI, 1.2 elsewhere) only widens the frame choice; the
  runnable check waits for every frame chosen.
* **Short exposures.** VIS frames named `...-2-0000000...` are the 89.5 s short exposures. They are included in both runs.
  Some observations have only the short exposure of a dither.

## Mosaics and MER

* **Deep vs wide MER products.** GOODS-S is a deep field. Its MER mosaics and catalogue are deep stacks (the catalogue XMLs say
  `DATA_RELEASE_DEEP`), much deeper than 1-3 observations of single frames. This is fine for the reference image (only used for
  pixel grid and alignment) but it matters for (1) the ring-excess veto, which is measured on the mosaic: set
  `merge.noise_match_sigma` (Eri VI wide mosaics: robust pixel sigma 0.00266; the GOODS-S wide-tiling mosaics are 0.0027-0.0028,
  so in practice almost nothing is added); (2) MER features (`point_like_prob` etc.), which must not be used in classifiers
  because they will not transfer. Do not mix the wide tiling (30' tiles) and the deep-field tiling (15' tiles) in one layout.
* **Several mosaic versions per tile** exist on IRSA (R1/R2, different dates). Use the one that belongs to the MER
  catalogue you merge against (for AM-1: DR1_R2).
* **MER object IDs are negative.** Test a match with `!= 0` (the merge writes 0 for no match).
* **`fpsf` is per catalogue.** The ring/core PSF fraction is refit on every merge (Eri VI 2.937e-4); never reuse it.

## Process hygiene

* **Never `pkill -f pattern` unanchored.** The pattern also matches (and kills) the shell that runs it, and your ssh session
  with it. Kill by PID, or anchor: `kill $(pgrep -f '^python -W ignore -m euclid_dolphot')`,
  `kill $(pgrep -f '^(calcsky|vismask|nispmask|splitgroups) ')`. A frame killed part-way is redone on the next start.
* **Graceful stop.** `touch <work_dir>/STOP`: running patches finish, no new ones start. Remove the file before restarting.
* **Shared machine load.** Cluster login machines are shared. Use explicit `--jobs` and `--threads`; jobs x threads is the core
  budget, and stage A's `prep_nproc x sky_threads` adds if both run. Check `uptime` before launching; oversubscription makes
  every OpenMP job slower, not just yours.
* **Run in the background properly.** `nohup setsid ... > log 2>&1 < /dev/null &`, so a closed terminal does not kill the queue.
* **First queue loop is slow.** Working out which frames touch each patch costs about 7 s per patch (232 patches: about 25 min
  before the first start). The result is cached per queue process.

## H forced pass

* **Alignment check.** H row i must be VIS+J row i. DOLPHOT keeps every warm-start star in order; `run_patch` checks the row
  count and the merge checks x, y of every row (`H rows do not line up`). If this ever fails, do not "fix" it by matching on
  position: rerun the H pass.
* The H forced pass needs the VIS+J DONE marker and the same `ref_vis` files; do not delete the VIS+J patch directory (or its
  `ref_vis*`) before H and the merge have run.
* H is shallower than VIS and J; requiring an H measurement roughly halves a faint sample.

## Merge

* A patch without `DONE` is skipped silently except for the `missing_patches` metadata entry and a printed list.
* Merge memory: every worker holds the MER catalogue (copy-on-write after fork) and a mosaic cutout. With 64 workers and the
  full MER parquet this is large; reduce `merge.nproc` if memory is tight.
