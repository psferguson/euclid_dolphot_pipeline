#!/usr/bin/env bash
# Build DOLPHOT 3.1 + Euclid module + Euclid PSFs with the local patches (scripted version of INSTALL.md).
#
#   usage: dolphot_patch/install_dolphot.sh <install-prefix> [MAXNIMG]
#     e.g. dolphot_patch/install_dolphot.sh $HOME/software/dolphot 128
#          dolphot_patch/install_dolphot.sh $HOME/software/dolphot 256     # separate tree: dolphot3.1_n256
#
# DOLPHOT is built in <prefix>/dolphot3.1 (MAXNIMG=128) or <prefix>/dolphot3.1_n<MAXNIMG> (any other value) because the
# install directory (BASEDIR) is compiled into the binaries and the tree cannot be moved afterwards.
# Needs: gcc (tested with 11.5), make, curl, tar, libgomp (OpenMP runtime), and either patch or git (for the diffs).
# The download site is http-only. Downloads are cached in <prefix>/downloads (~0.5 GB, mostly the VIS PSFs).
set -euo pipefail

PREFIX=${1:?usage: install_dolphot.sh <install-prefix> [MAXNIMG]}
MAXNIMG=${2:-128}
URL=http://americano.dolphinsim.com/dolphot
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PREFIX=$(mkdir -p "$PREFIX" && cd "$PREFIX" && pwd)
DL=$PREFIX/downloads
if [ "$MAXNIMG" = 128 ]; then TREE=$PREFIX/dolphot3.1; else TREE=$PREFIX/dolphot3.1_n$MAXNIMG; fi
[ -e "$TREE" ] && { echo "$TREE already exists; remove it first"; exit 1; }
mkdir -p "$DL"

# 1. downloads: base code, Euclid module, empirical PSFs (VIS per quadrant; NISP Y/J/H per detector)
for f in dolphot3.1.tar.gz dolphot3.1.Euclid.tar.gz Euclid_VIS.tar.gz Euclid_Y.tar.gz Euclid_J.tar.gz Euclid_H.tar.gz; do
    [ -s "$DL/$f" ] || curl -fSL --retry 5 -o "$DL/$f" "$URL/$f"
done

# 2. unpack. Both code tarballs unpack to ./dolphot3.1/ ; build in a staging dir, then rename to the final tree name
STAGE=$PREFIX/.stage_$$
mkdir "$STAGE" && cd "$STAGE"
tar xzf "$DL/dolphot3.1.tar.gz"
tar xzf "$DL/dolphot3.1.Euclid.tar.gz"
# PSF tarballs unpack under dolphot2.1/euclid/data (an upstream naming leftover): move the files into euclid/data
mkdir psf && (cd psf && for f in VIS Y J H; do tar xzf "$DL/Euclid_$f.tar.gz"; done)
cp psf/dolphot2.1/euclid/data/* dolphot3.1/euclid/data/
rm -rf psf
mv dolphot3.1 "$TREE"
cd "$PREFIX" && rmdir "$STAGE"
cd "$TREE"

# 3. patches: Makefile (stdint.h, OpenMP, USEEUCLID, MAXNIMG=128) and the powell() soft-fail in dolphot.c
cp Makefile Makefile.orig
apply_diff() {   # unified diffs with a/ b/ style paths (-p1); git apply if there is no patch command
    if command -v patch >/dev/null; then patch -p1 < "$1"
    elif command -v git >/dev/null; then GIT_CEILING_DIRECTORIES=$(dirname "$TREE") git apply -v -p1 "$1"
    else echo "need either patch or git to apply $1"; exit 1; fi
}
apply_diff "$HERE/Makefile.diff"
apply_diff "$HERE/powell.diff"
if [ "$MAXNIMG" != 128 ]; then
    sed -i "s/-DMAXNIMG=128/-DMAXNIMG=$MAXNIMG/" Makefile
fi
grep -n "MAXNIMG\|USEEUCLID=1\|THREADED=1\|stdint" Makefile

# 4. build (BASEDIR = $(pwd) is baked in by the Makefile)
make > make.log 2>&1 || { echo "make failed; see $TREE/make.log"; exit 1; }

# 5. checks
for t in dolphot calcsky vismask nispmask splitgroups euclidprocmosaic; do
    [ -x bin/$t ] || { echo "MISSING bin/$t"; exit 1; }
done
ldd bin/dolphot | grep -q libgomp || echo "WARNING: bin/dolphot is not linked against libgomp (not threaded?)"
ls euclid/data/*.psf | wc -l | xargs echo "PSF files in euclid/data (expect 192):" 
echo "built $TREE   -> add $TREE/bin to PATH, or set dolphot.dir in the field config"
