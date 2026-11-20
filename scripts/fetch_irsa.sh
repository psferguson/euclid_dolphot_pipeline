#!/bin/bash
# Download DR1 calibrated frames from the IRSA public S3 bucket.
# usage: fetch_irsa.sh <outdir> <file_path-relative keys...>   (keys like dr1/NIR/3590/EUC_...fits)
out=$1; shift; mkdir -p "$out"
B=https://nasa-irsa-euclid-dr1.s3.amazonaws.com
printf '%s\n' "$@" | xargs -P ${FETCH_P:-6} -I{} sh -c 'f=$(basename {}); [ -s "'"$out"'/$f" ] && exit 0; curl -sS --retry 5 -o "'"$out"'/$f.part" '"$B"'/{} && mv "'"$out"'/$f.part" "'"$out"'/$f" && echo "done $f"'
