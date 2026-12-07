# Instructions for agents working in this repository

This file is for any AI agent (Claude Code, Codex, Cursor, ...) or new collaborator who is asked to run, monitor, fix or
extend the pipeline. It is deliberately generic; the dated, run-specific history is in `docs/HANDOFF_pipeline_improvements.md`
and `docs/next_runs.md`. Keep this file short and keep it current: when a rule below stops being true, change it.

The repository was renamed from `euclid_dolphot_validation` to `euclid_dolphot_pipeline` on 2026-12-07. Old paths and
links with the old name (in docs, handoffs, remotes of existing clones) still refer to this repository; GitHub redirects
the old URL. The Python package is `euclid_dolphot` and did not change.

## 1. What this is

PSF photometry of Euclid DR1 calibrated frames with DOLPHOT 3.1 + the Euclid module: VIS and NISP J fitted jointly, H (and
optionally Y) as forced passes at the VIS+J positions, merged into one stellar catalogue per field with star/galaxy columns.
Read in this order before touching anything:

1. `README.md` (pipeline diagram, large-area workflow, cost table, conventions, testing).
2. `INSTALL.md` (DOLPHOT build with the patches in `dolphot_patch/`; the Python env).
3. `docs/pipeline.md` (stage by stage, how the production runs were reproduced).
4. `docs/gotchas.md` (everything that has already cost days; do not undo the handling described there).
5. `configs/README.md` (every config key; "Running on another machine" for the `EDV_*` environment variables).

## 2. How a run is started, watched and stopped

* Everything goes through one config: `python -m euclid_dolphot <stage> --config configs/<field>.yaml` (`edv <stage>` and
  `edv-<stage>` are the same). `run-field` does select -> fetch -> prep -> patches -> queue -> merge.
* Always `--dry-run` first. It prints frames, GB, patches, disk and a core-hour estimate and writes nothing.
* Run the driver detached (`screen` or `nohup setsid ... < /dev/null &`), log to `<field>.out`, and launch from `$EDV_ROOT`.
* **One driver per config.** The queue has no task locking; two drivers on the same config run the same patches twice.
* Monitor with `edv status --config C` (done / gave up / failed / todo per role, fallbacks, CPU core-h; writes
  `<work>/failed_tasks.csv`), `tail <work>/queue.log`, and `uptime`.
* Stop gracefully with `touch <work_dir>/STOP` (running patches finish, no new ones start). Remove it before restarting.
* Everything is restartable with the same command. The state lives on disk, not in the process: `<frame>.chips.json`
  (stage A), `DONE` / `FAILED` / `GAVEUP` / `P1DONE` markers per task, `.gc` markers in streaming mode, `provenance.json`
  per task. A killed driver loses at most the patches that were running.
* A `GAVEUP` task has used up its retry ladder (`retry:` in the config). Its VIS+J photometry may still be complete while a
  forced role (H) gave up: those rows get empty H columns in the catalogue. `edv queue --retry-gaveup` retries them.

## 3. Rules that protect running work

* **Do not pull, checkout, rebase or edit code in a checkout or worktree that a running job imports.** Python modules are
  imported lazily; changing files under a running driver changes its behaviour mid-run. Make a separate worktree for new
  code and start new runs from it.
* **Do not commit from a checkout that cannot push** (shared cluster checkouts often have no credentials). Commit and
  push from a clone that can, then `git pull` elsewhere, or the clones diverge (this happened once; see the handoff).
* **Never `pkill -f <pattern>` unanchored.** The pattern matches the shell that runs it, any watcher loop that contains
  the pattern in its own command line, and sometimes your ssh session. Kill by PID (`pgrep -f '^python ... -m euclid_dolphot'`)
  and, after any automated kill-and-relaunch, verify within minutes that the new driver is actually running.
* **Shared machines.** `cores: {jobs, threads}` x roles plus `prep_nproc x sky_threads` is the budget. Check `uptime` before
  launching; oversubscribing slows every OpenMP job. Do not install anything into a shared conda env; for tests make a
  throwaway venv on top of it (README, "Testing").
* **Disk.** Do not delete raw frames before stage A has finished for all of them. Do not delete a VIS+J patch directory (or
  its `ref_vis*` files) before every forced role and the merge have run. Keep the `.psf.fits` images (artificial stars need
  them). Any deletion larger than a scratch file needs an explicit instruction from the owner, naming the directory.
* **Config edits during a run** are read only by stages that start afterwards (the queue reads `cores` at start; the
  streamer reads `chunk` when it builds its chunk list). Say so when you change one, and record the date and reason in a
  trailing comment on the key.

## 4. Changing code

* Run the unit tests (`pytest`, ~20 s, no network or DOLPHOT needed; `-m integration` needs the data tree). Add a test
  for any behaviour change; `tests/conftest.py` has a fake `dolphot` that can crash on demand.
* Every config key must be documented in `configs/README.md`. Do not change the behaviour of existing configs silently:
  new behaviour is opt-in, or it is listed under "What changed" in `README.md` with the date.
* Record what you changed and why in the commit message in plain words (what problem, what evidence, what was measured).
  Keep docs in step with code in the same commit.
* DOLPHOT constraints that shape the code (bare file names and `cwd`, compiled-in `MAXNIMG` and `BASEDIR`, the `powell()`
  patch, forced rows aligned one-to-one) are in `docs/gotchas.md`. Do not "fix" an H alignment failure by matching on
  position; rerun the forced pass.

## 5. Delivering results

A finished field is staged as `results/<field>/` with, at least:

* `<field>_<depth>_dolphot.parquet` (+ `_patch_stats.csv`), and for split runs the per-half files plus a combined file with
  re-indexed ids;
* `README.md`: region, mode (single / two pass, lean pass 1, forced roles), headline counts, the list of fallback and
  `GAVEUP` patches with the reason, the recommended magnitude range, and a changelog;
* `provenance/`: the config(s) used, merge logs, `failed_tasks.csv`, code version, `md5sums.txt`.

Verify checksums after every copy (cluster -> staging host -> cloud storage) and report the md5 in the summary.

## 6. Reporting to the owner

* Lead with the state: patches done / to go per half, estimated finish, anything that gave up or failed, load.
* Quote numbers from `edv status` and the logs, not from memory. If something could not be verified (expired credentials,
  unreachable host), say so first and say what is unverified.
* When you made a mistake that cost compute time, say so explicitly, with the time lost and the fix.
* Do not ask before reversible, in-scope actions (reading logs, restarting a dead driver with the same command). Do ask
  before deleting data, changing core budgets on a shared machine, or starting a run that was not requested.

## 7. Known deployments (as of 2026-12-07; verify before relying on them)

* Fermilab des90 / des91 (112 cores each, shared NFS under `/data/delve01.a/data/pferguso/dolphot/`): production runs.
  Code worktree `edv_main`, `EDV_ROOT=.../eri5`, DOLPHOT builds under `.../software/`, Python env
  `~/.conda/envs/dolphot`. Kerberos tickets expire daily; the checkout there has no push credentials.
* UW arnor / gondor (shared `/astro/store/shire`): staging of finished catalogues under
  `.../projects/euclid/dr1/dolphot/results/<field>/`, Google Drive uploads with rclone, `gh` authenticated.
