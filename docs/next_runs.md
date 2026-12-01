# Next runs on the 112-core machine (written 2026-11-24)

Ret II (single pass, then two pass) and Fornax 7 (0.5 deg), run where Eri V (`eri5_2deg`) is running. Use the same shell
setup as Eri V (`dolphot` env, `EDV_ROOT`, `EDV_DOLPHOT_DIR`, `EDV_SFD_*`; configs/README.md, "Running on another machine"),
run inside `screen`, and launch from `$EDV_ROOT`.

## 0. Before starting

```bash
cd /path/to/euclid_dolphot_validation && git pull      # needs commit e8e00a4 (two-pass code) + configs/fornax7_0p5deg.yaml
cd $EDV_ROOT
df -h .                                                # Ret II ~1.3 TB, Fornax 7 ~0.42 TB, on top of Eri V (~830 GB)
uptime                                                 # cores: see "Core budget" below
```

## 1. Ret II, single pass  (catalogue: results/ret2_1deg/ret2_1deg_dolphot.parquet)

```bash
edv run-field --config configs/ret2_1deg.yaml --dry-run                 # check: 168 frames, 663 GB, 238 patches
edv run-field --config configs/ret2_1deg.yaml --yes >> ret2.out 2>&1
```

## 2. Ret II, two pass  (catalogue: results/ret2_1deg/ret2_1deg_2pass_dolphot.parquet)

Only after step 1 has finished (every pass-2 patch needs its pass-1 `DONE`), on the same machine, with the chips still on
disk (ret2_1deg is not streamed, so nothing is deleted; do not turn `stream:` on for it).

```bash
edv run-field --config configs/ret2_1deg_2pass.yaml --steps queue,merge --yes >> ret2_2pass.out 2>&1
```

Pass 1 is not rerun: `two_pass.pass1_from: work/ret2_1deg/patches` links it. Logs and patch outputs go to
`work/ret2_1deg_2pass/`. Artificial-star tests on this catalogue must use each patch's `dolphot_p2.param`.

## 3. Fornax 7, 0.5 deg  (catalogue: results/fornax7_0p5deg/fornax7_0p5deg_dolphot.parquet)

Radius 0.5 deg keeps the field 0.59 deg from the Fornax dSph centre (the 1-deg config, fornax7_1deg.yaml, reaches 0.09 deg).

```bash
edv run-field --config configs/fornax7_0p5deg.yaml --dry-run            # check: 56 frames, 215 GB, 68 patches
edv run-field --config configs/fornax7_0p5deg.yaml --yes >> fornax7.out 2>&1
```

## Core budget

Ret II and Fornax 7 use DOLPHOT 6 jobs x 10 threads = 60, plus 4 x 4 = 16 while frames are prepped. Run them **one after
the other**, not together. Alongside Eri V at 2 x 16 = 32 that is ~108 of 112 cores; if Eri V is raised (e.g. 6 x 12),
lower `cores.jobs` here so the total stays <= 112.

## Monitoring / stopping

```bash
grep -E "started|finished" work/ret2_1deg/queue.log | tail        # "(N running, M to go)"
tail work/ret2_1deg/queue.log work/ret2_1deg_2pass/queue.log work/fornax7_0p5deg/queue.log
touch work/<field>/STOP     # graceful stop: running patches finish, none start; rm it before restarting
```
Every run is restartable with the same command (finished patches, frames and chips are kept).
