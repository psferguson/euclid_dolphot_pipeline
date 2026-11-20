# Installation

Two parts: DOLPHOT 3.1 with the Euclid module (C, built with patches), and the Python package in this repository.
Tested on Rocky Linux 9.8, gcc 11.5, python 3.12.

## 1. DOLPHOT 3.1 + Euclid module + PSFs

The quick way is the script, which does everything below (it downloads about 0.5 GB):

```bash
dolphot_patch/install_dolphot.sh $HOME/software/dolphot 128     # -> $HOME/software/dolphot/dolphot3.1
dolphot_patch/install_dolphot.sh $HOME/software/dolphot 256     # optional second build -> .../dolphot3.1_n256
```

The steps by hand:

### 1.1 Sources

Everything comes from <http://americano.dolphinsim.com/dolphot/>. The site is **http only**, so use `curl` (browsers
and `https` tools may refuse). Files needed:

| file | content |
|---|---|
| `dolphot3.1.tar.gz` | base DOLPHOT 3.1 (unpacks to `dolphot3.1/`) |
| `dolphot3.1.Euclid.tar.gz` | Euclid module (adds `dolphot3.1/euclid/`: `vismask`, `nispmask`, `euclidprocmosaic`, PSF-fit code) |
| `Euclid_VIS.tar.gz` (397 MB) | empirical VIS PSFs, one per quadrant (`VIS.DETxxQ.psf`, 144 files) |
| `Euclid_Y.tar.gz`, `Euclid_J.tar.gz`, `Euclid_H.tar.gz` (44 MB each) | NISP PSFs, one per detector (`{Y,J,H}.DETxx.psf`, 16 each) |

Do not use `dolphot2.1.Euclid.tar.gz` (the old base version). The link to `dolphotEuclid.pdf` on the web page returns
a 404 stub; the real manual is `dolphot3.1/euclid/dolphotEuclid.pdf` inside the Euclid tarball.

```bash
P=$HOME/software/dolphot; mkdir -p $P/downloads && cd $P/downloads
for f in dolphot3.1.tar.gz dolphot3.1.Euclid.tar.gz Euclid_VIS.tar.gz Euclid_Y.tar.gz Euclid_J.tar.gz Euclid_H.tar.gz; do
    curl -fSL -O http://americano.dolphinsim.com/dolphot/$f
done
cd $P
tar xzf downloads/dolphot3.1.tar.gz
tar xzf downloads/dolphot3.1.Euclid.tar.gz            # both unpack into ./dolphot3.1/
mkdir tmp && cd tmp && for f in VIS Y J H; do tar xzf ../downloads/Euclid_$f.tar.gz; done
cp dolphot2.1/euclid/data/* ../dolphot3.1/euclid/data/    # the PSF tarballs unpack under a "dolphot2.1/" path
cd .. && rm -rf tmp
```

After this `dolphot3.1/euclid/data/` holds 192 `.psf` files plus `nispfilters.dat` and `visfilters.dat`.

### 1.2 Patches

Build in the directory where DOLPHOT will live: **`BASEDIR` is compiled in** (`BASE_DIR = $(shell pwd)`), and the PSFs
are found through it, so the tree cannot be moved or copied after the build.

```bash
cd $P/dolphot3.1
cp Makefile Makefile.orig
patch -p1 < <path-to-repo>/dolphot_patch/Makefile.diff     # no `patch` command? use: git apply -p1 <diff>
patch -p1 < <path-to-repo>/dolphot_patch/powell.diff
```

**`Makefile.diff`** (against the stock Makefile):

| change | why |
|---|---|
| `FC=$(CC)` (was `g77`) | no Fortran needed without PGPLOT |
| `CFLAGS += -include stdint.h` | `euclid/pam.h` and `vismask.c` use `uint32_t` without including the header; gcc 11 fails, macOS does not |
| `THREADED=1`, `THREAD_CFLAGS= -DDOLPHOT_THREADED -D_REENTRANT -fopenmp`, `THREAD_LIBS= -lgomp` | the OpenMP build; threads are set with `OMP_NUM_THREADS`. (With clang use `-lomp` and add `-Xclang` before `-fopenmp`.) |
| `USEEUCLID=1` | builds the Euclid module into `dolphot` and the Euclid tools (`vismask`, `nispmask`, `euclidprocmosaic`, ...) |
| `-DMAXNIMG=128` (was 100) | maximum number of images per run. Eri VI patches reach 102 images, and `dolphot` refuses more. Raise it further if a field needs more: GOODS-S depth B and C patches exceed 127 images, so they use a second tree built with `MAXNIMG=256` |

`MAXNSTARS=2000000` and `-DNAN_PRINT` are already in the stock Makefile and are kept.

**`powell.diff`** (patch to `dolphot.c`): the reference-image WCS polynomial fit calls the Numerical Recipes routine
`powell()`, which calls `nrerror("powell exceeding maximum iterations.")` and so kills the whole run when `ITMAX`
(10000) is reached. The starting guess for that fit is already good (about 1e-4 px), so the patch makes only that one call
(`aminfuncWCSref`) keep its current best fit and return, printing a warning, instead of exiting. The rms after the fit
is about 1e-6 px. Without the patch about 10 % of the Eri VI patches died at this point. All other uses of `powell()`
are unchanged.

### 1.3 Build

```bash
make > make.log 2>&1
```

Expect many `-Wformat-overflow` warnings and no errors. The build takes a few minutes.

### 1.4 Checks

```bash
ls bin/dolphot bin/calcsky bin/vismask bin/nispmask bin/splitgroups bin/euclidprocmosaic
ldd bin/dolphot | grep gomp          # must list libgomp.so.1 (threaded build)
ls euclid/data/*.psf | wc -l         # 192
bin/calcsky                          # no arguments: prints "Usage: ./calcsky <fits base> <inner radius> ..."
bin/dolphot                          # prints "Usage: ./dolphot <output> <<options>>"
grep -n MAXNIMG Makefile             # the value you built
```

Either put `$P/dolphot3.1/bin` on `PATH` or set `dolphot.dir: $P/dolphot3.1` in the field config; the pipeline then
puts that `bin/` first on `PATH` for every tool call.

## 2. Python environment

```bash
conda env create -f environment.yml        # env "dolphot": python 3.12, numpy, pandas, pyarrow, astropy, scipy,
conda activate dolphot                     # matplotlib, pyyaml, pyvo; installs this package with pip -e .
# or into an existing env:
pip install -e .
```

Checks:

```bash
python -c "import euclid_dolphot; print(euclid_dolphot.__version__)"
python -c "from euclid_dolphot.config import load_config; c = load_config('configs/goodss.yaml'); print(c.centre, list(c.depths))"
edv --help
```

`healpy` is needed only for the SFD98 E(B-V) lookup in the merge (and HEALPix depth maps, not yet implemented). In the
reference setup it lives in a separate env, and the merge calls it through a subprocess: set `sfd.python` in the config.
If you install healpy in the main env, leave `sfd.python` out. The SFD map itself
(`sfd.map`, HEALPix, equatorial, NEST, nside 2048) is built once with `scripts/build_sfd_map.py` (needs `dustmaps`).

## 3. Disk and CPU

* Raw frames: 7.3 GB per VIS frame, 0.8 GB per NISP frame; a 1-degree field is about 140 frames (about 0.7 TB). They can be
  deleted once stage A has finished (see `docs/gotchas.md` about interrupted prep).
* Chip pool (after stage A): roughly 0.4-0.5 TB for a 1-degree field. About 20 MB of `.phot` per patch.
* A VIS+J patch takes 10-25 min on 24-32 OpenMP threads. See `docs/pipeline.md` for core budgeting.
