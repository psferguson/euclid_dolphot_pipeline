# Handoff: euclid_dolphot_validation pipeline improvements (2026-11-30)

Written by Claude Code from the FNAL monitoring session of 2026-11-20 to 2026-11-30, for whoever picks up the
pipeline next (agent or human). It records the problems seen while running Ret II, Eri V, Eri VI and Fornax 7 on
des90/des91, and the improvements discussed but NOT implemented. Nothing below has been coded unless stated.

## 0. State of the repo and the runs

- The FNAL checkout is `/data/delve01.a/data/pferguso/dolphot/euclid_dolphot_validation` (NFS, shared by des90 and
  des91), branch `main`. Commit `5e94954` ("stream.py restart fix; FNAL core budgets; fornax7 two-pass config") was
  made there on 2026-11-30 but could NOT be pushed (HTTPS remote, no credentials on des91). Until it is pushed, this
  clone on arnor lacks: the `stream.py` restart fix (section 4), the des90/des91 core budgets in `configs/eri5_*.yaml`
  and `configs/fornax7_1deg.yaml`, and the new `configs/fornax7_1deg_2pass.yaml`. Push it before `git pull`-ing
  anywhere, or the FNAL checkout will diverge.
- Finished catalogues, all staged on arnor under `~/projects/euclid/dr1/dolphot/results/<field>/` with
  `INSTRUCTIONS.md`, `provenance/` and verified md5sums: `ret2_1deg` (single + two pass), `eri5_2deg` (single),
  `fornax7_1deg` (single; the two-pass run was at 258/424 tasks on des90 at 23:48 CST 2026-11-30, expected to
  merge ~midday 2026-12-01, and should be copied next to the single-pass file when done).
- des91 is idle. des90 is running the Fornax 7 two-pass in screen `fornax7_2pass`.

## 1. Two-pass scheme: make pass 1 cheaper

Context. `two_pass.enabled: true` runs DOLPHOT twice per VIS+J patch (`euclid_dolphot/run_patch.py`,
`Runner.run` -> `_pass1_and_psfstars`): pass 1 with the standard `dolphot.param`, then `psfstars.select` picks PSF /
alignment stars from the pass-1 `.phot` (type 1, S/N >= 10 per band, sharp in [-0.04, 0.3], crowd <= 0.5, overall
S/N >= 65 relaxed 50/35/25 until >= `nmin` = 150 stars), then pass 2 with `dolphot_p2.param` (`psfstars`,
`alignstars`, `psfoff = 0`). Pass 1 is a full-quality run whose only product we keep is that star list, so it is
~50% of the cost of a two-pass field (ret2: pass 2 took about as long as the single-pass run, 2246 s on the benchmark
patch t102016007_11 at 12 threads).

Proposal (from the DOLPHOT 3.1 manual and the Euclid module guide; see `tools.PARAM_LINES` for the current values):

| parameter | now | pass-1 value | why it is safe |
|---|---|---|---|
| `SecondPass` | 1 | 0 | no second detection iteration; PSF stars are bright and found in the first |
| `PSFPhotIt` | 2 | 1 | one PSF-fit iteration is enough for bright isolated stars |
| `ApCor` | 1 | 0 | aperture corrections are redone in pass 2 anyway |
| `SigFind` / `SigFinal` | 4.5 / 5.0 | ~10 / ~10 | drop faint sources; the selection cut is S/N >= 10 per band |
| `RPSF` (optional) | 15 | 10 | smaller fit radius, cheaper; Euclid guide suggests 10 |
| `SigPSF` (optional) | 5.0 | 20 | only bright stars contribute to the PSF solution in pass 1 |

Keep unchanged in pass 1: `PSFres`, `FitSky`, all alignment parameters (`Align`, `AlignIter`, `AlignTol`, `UseWCS`),
`img_RPSF`/`img_apsky`. Pass 2 re-derives the alignment from `alignstars` but the PSF-star selection relies on the
pass-1 `sharp` and `crowd` being measured properly, and those need the sky fit and PSF residuals.

Implementation sketch (not done):
1. Add a config block `two_pass.pass1_overrides: {SecondPass: 0, PSFPhotIt: 1, ApCor: 0, SigFind: 10, SigFinal: 10}`.
2. In `_pass1_and_psfstars`, when running its own pass 1 (the `else` branch, `src = "pass1=own"`), write
   `dolphot_p1.param` = `dolphot.param` with those lines replaced (same trick as `psfstars.pass2_param`) and run
   DOLPHOT with `-pdolphot_p1.param`. The `pass1_from` branch is unaffected (it reuses a finished single-pass run).
3. Benchmark on t102016007_11 of ret2 (single-pass baseline 2246 s, 12 threads): wall time of pass 1 with and
   without overrides, and check the selected PSF-star list is essentially the same set (overlap > 90%, same S/N step).
4. Risk: with `SigFind = 10` a very sparse patch may fall below `min_stars` (see section 3); the relaxation steps in
   `psfstars.select` should then be extended rather than the detection threshold lowered.

Expected gain: pass 1 at perhaps 30-50% of the current cost, so a two-pass field at ~1.4x instead of 2x the
single-pass cost. Only worth doing if two-pass becomes the default (see section 5).

## 2. DOLPHOT crashes in crowded patches (the biggest hole in the catalogues)

Two reproducible crash modes, both in the DOLPHOT binary (`dolphot3.1_n256`, source at
`/data/delve01.a/data/pferguso/dolphot/software/dolphot3.1_n256/`, patched Makefile for maxnimg 256):

(a) `dolphot: dolphot.c:1807: eval: Assertion '!isnan(M)' failed.` (rc -6). Seen on: ret2 pass 2 VIS+J
    (t102016436_11, t102015582_10, t102015581_21, t102016438_23; all reproduced on retry), eri5 H (t102021941_12),
    Fornax 7 pass 2 VIS+J (t102036132_10). The assertion is at the end of `eval()`:
    `M = 1./sqrt(C*C + 0.25); if (SearchMode == 0) M *= S/SS;` so with our `SearchMode = 1`, M is NaN only when the
    chi `C` is NaN, i.e. a star whose fit had no valid pixels / zero total weight (`twt`) upstream. A one-line guard
    (`if (isnan(M)) M = 0;` or returning a huge value so the star is rejected) would stop the abort at the cost of
    one bad star instead of the whole patch. Reproduce on t102016436_11 (ret2, pass 2) which dies in ~minutes.
    Worth checking first whether a specific input chip (saturated star, NaN-filled border, zero-variance region) is
    the trigger: all cases are in crowded or bright-star regions.

(b) Segfault (rc -11) in the forced H pass, always right after `Reading <name>.xyt ... N stars` in `<name>.log`.
    Seen on: ret2 pass 2 (t102016871_31), eri5 (t102021455_01, t102020494_00), Fornax 7 single pass
    (t102036132_03). In t102021455_01 the preceding alignment lines show one image with only 11 matched stars and
    another with 97 and a 1.4 px offset, versus ~4900 for the rest; so the hypothesis is that the warm-start
    position transform for a poorly aligned image (edge chip with little overlap) reads out of bounds. Reproduce on
    t102021455_01 H (eri5, chips still on des91 unless gc removed them; the ret2 one is safest since ret2 is not
    streamed). Try: drop images with < ~50 matched stars from the H image list (a `frame_pad` / overlap cut in
    `Runner.chips_for`), or `UseWCS = 2` so the initial transform comes from the WCS.

Pipeline-side mitigation regardless of the DOLPHOT fix: in `run_patch.Runner.run`, on rc -6 / -11 retry the patch
once with a fallback (for VIS+J: `SearchMode = 0` or a smaller `RPSF`; for H: fewer images), and record the fallback
in the DONE line so the merge can flag the patch. Today a failed task is only retried on a fresh queue start
(`queue.run_queue`, `failed` set), and the retry reproduces the crash, so the patch is simply absent from the
catalogue (pass-2 VIS+J failures drop the whole patch; H failures leave `mag_H = 99`).

## 3. Two-pass refusing sparse patches

`_pass1_and_psfstars` raises when fewer than `two_pass.min_stars` (10) PSF stars survive selection. Hit on Fornax 7
pass 2 patch t102037331_22 (8 stars), a partially covered edge patch. Better: fall back to the pass-1 photometry for
that patch (copy / symlink the pass-1 `.phot` as the pass-2 output, note `pass2=fallback:pass1` in DONE) so the
two-pass catalogue stays complete, and let the merge carry a per-patch `pass` column. Also consider a last
relaxation step in `psfstars.select` (S/N >= 15 overall) before giving up.

## 4. Streaming restarts (done, unpushed)

`stream.py` `Streamer.stage_in` re-fetched and re-prepped every frame of already-finished chunks after a restart,
because gc had deleted their raw/chips and `state(f) != "prepped"` was true again. Fixed in commit 5e94954 by also
requiring `n_done(f) < len(need[f])`. Verified on the eri5 relaunch of 2026-11-26 (chunks 1-31 skipped in seconds).

## 5. Single-pass vs two-pass: decide which is the product

Ret II: single pass 1,268,115 `star_paper` / 638,932 `galaxy`; two pass 1,004,634 / 711,478, with nearly identical
row counts (4.75 M). Pass 2 reclassifies ~20% of stars as galaxies. Until that is understood (sharpness distribution
shift? crowd?), it is not clear which catalogue to compare with MER, and two-pass doubles every field's cost. Task 6
of `results/ret2_1deg/INSTRUCTIONS.md` on arnor is the analysis that answers this; the Fornax 7 two-pass file will
give the crowded-field version. If two-pass wins, do sections 1 and 3 first.

## 6. Y band

Every config uses `frame_select.filters: [VIS, NIR_J, NIR_H]`. Keith's colour question may involve Y, which is
invisible to all current catalogues. Adding Y means fetching the Y frames (same S3 layout as J/H), masking/prepping
them (`prep_frames.nispmask`), and either a forced Y pass modelled on the H pass (`Runner.run(band="Y")`, `bands`
tuple in `queue.run_queue`, merge columns `mag_Y` etc.) or including Y in the joint run. The forced-pass route is
mechanical; the joint route changes the detection image set and all existing catalogues would need re-running.

## 7. Smaller things

- `pkill -f` / `pgrep -f` on the FNAL machines match the calling shell if the pattern string appears in its command
  line; kill by PID or use `[f]ornax7` style patterns.
- Orphaned `curl` downloads survive killing the driver; kill them by PID and remove fresh `.part` files before a
  relaunch, or `frames.fetch` will treat them as in-progress.
- The screen launcher scripts used at FNAL are `~/launch_runs.sh` (des91) and `~/launch_fornax_des90.sh` (des90);
  they export `EDV_ROOT`, `EDV_DOLPHOT_DIR`, `EDV_SFD_MAP`, `EDV_SFD_PYTHON` and prepend the conda env to PATH.
  `setup.sh` in the repo dir (untracked) does the same for an interactive shell but starts with `git pull`.
- The STOP file (`<work_dir>/STOP`) stops the queue gracefully between tasks; in streaming mode the driver still
  finishes the current chunk's fetch.
- Rough costs at FNAL (112 cores): a 1 deg wide-survey field is ~600 GB raw, 1-2 h to fetch, ~1 day of queue at
  9-11 jobs x 10 threads; a 2 deg field (eri5, 853 patches) streamed in 66 chunks took ~4.5 days at 6 x 12.
