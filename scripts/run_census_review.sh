#!/usr/bin/env bash
# Base models and independent alignments are additional immutable pilot products.
set -euo pipefail; umask 022; export LC_ALL=C PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
R=${PROJECT_ROOT:-/moosefs/erikg/fgfr3-tacc3}; [[ $(findmnt -n -o TARGET -T "$R") == /moosefs ]]
export TMPDIR=$R/scratch/fusion-census-v1 RAYON_NUM_THREADS=12 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
D=$R/results/fusion-census-v1; P=$D/pilot-01; I=$R/indexes/fusion-census-v1/splice-hq-v1; A=$R/results/syng-flnc-v1/annotation
mode=${1:?local or splice}; case $mode in splice|local);; *)exit 2;; esac
src=$(realpath "$(dirname "$0")"); test -s "$P/fixture/gate.json"; dest=$D/pilot-01-$mode; exec 9>"$D/.$mode.lock"; flock -n 9; [[ ! -e $dest ]]
stage=$(mktemp -d "$TMPDIR/${mode}.XXXXXXXX"); chmod 755 "$stage"; cd "$stage"; echo "Review stage: $stage"
cp "$src"/census_refine.py .; cp "$src"/run_census_review.sh .; cpus=$(python3 -B -c 'import os;print(",".join(map(str,sorted(os.sched_getaffinity(0))[:12])))')
if [[ $mode == splice ]]; then
  cp "$src"/census_splice_compare.py .; sha256sum *.py *.sh > methods.sha256
  python3 -B census_splice_compare.py gate "$P/fixture" fixture
  for axis in CHM13 GRCh38; do
    /usr/bin/time -v -o "$axis.time" taskset -c "$cpus" python3 -B census_splice_compare.py scan "$I/$axis.mmi" "$P/walk/sample.fa" "$axis"
  done
  python3 -B census_splice_compare.py compare "$P" .; sha256sum comparison.json nomination-review.tsv.gz {CHM13,GRCh38}/* > outputs.sha256
else
  cp "$src"/census_base_gate.py .; sha256sum *.py *.sh > methods.sha256; python3 -B census_base_gate.py "$P/fixture" fixture
  /usr/bin/time -v -o refine.time python3 -B census_refine.py "$P/nominations/nominations.tsv" "$P/walk/sample.fa" "$R/indexes/syng/chm13-grch38-flnc-v1/inputs/references.fa" "$A/references.fa.fai" "$A/chm13.graph-path.gff3.gz" local; sha256sum local/* > outputs.sha256
fi
mv -T "$stage" "$dest"; echo "PILOT REVIEW PUBLISHED: $dest"
