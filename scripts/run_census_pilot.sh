#!/usr/bin/env bash
# Stage 1: synthetic gates, then fixed hash bucket 0/100. No known fusion data as inputs.
set -euo pipefail; umask 022; export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
R=${PROJECT_ROOT:-/moosefs/erikg/fgfr3-tacc3}; [[ $(findmnt -n -o TARGET -T "$R") == /moosefs ]]
repo=$(realpath "$(dirname "$0")/.."); export TMPDIR=$R/scratch/fusion-census-v1 RAYON_NUM_THREADS=12 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
rev=7ba9a30b9a388f5a54bbbff830bd79b5a524abd4; T=$R/tools/fusion-census-v1; W=$R/indexes/syng/chm13-grch38-flnc-v1
D=$R/results/fusion-census-v1; ann=$R/results/syng-flnc-v1/annotation/chm13.graph-path.gff3.gz
mkdir -p "$TMPDIR" "$D"; cd "$D"; exec 9>.pilot.lock; flock -n 9; [[ ! -e pilot-01 ]] || { echo 'Not replacing published pilot' >&2; exit 1; }
stage=$(mktemp -d "$TMPDIR/pilot.XXXXXXXX"); chmod 755 "$stage"; cd "$stage"; echo "CENSUS pilot staging: $stage"
mkdir methods; cp "$repo"/scripts/{census_fixture.py,census_walk.rs,census_nominate.py,run_census_pilot.sh} methods/; cp "$T"/{build.sha256,census-walk} methods/; (cd "$T"; sha256sum --quiet -c build.sha256)
sha256sum methods/* > methods.sha256; cp "$W/graph/validation.json" "$W/inputs/path-counts.json" .; git -C "$repo" rev-parse HEAD > parent-repo-commit.txt
# Keep stages sequential. Affinity also caps any native threads created by dependencies.
cpus=$(python3 -B -c 'import os;print(",".join(map(str,sorted(os.sched_getaffinity(0))[:12])))'); export PYTHONUNBUFFERED=1
taskset -c "$cpus" python3 -B methods/census_fixture.py fixture "$R/tools/impg-$rev/bin/impg" methods/census-walk | tee fixture.log
/usr/bin/time -v -o walk.time taskset -c "$cpus" methods/census-walk "$W/graph/pan" "$W/inputs/references.fa" "$W/inputs/flnc.fa" walk 100 0 12
/usr/bin/time -v -o nominate.time taskset -c "$cpus" python3 -B methods/census_nominate.py walk "$ann" nominations
# Retain the sampled FASTA and sparse map to replay downstream refinements without touching v1.
sha256sum walk/{sample.fa,walk.json,contigs.tsv,CHM13.tsv,GRCh38.tsv} nominations/* fixture/gate.json > outputs.sha256
mv -T "$stage" "$D/pilot-01"; echo 'CENSUS BLIND PILOT NOMINATIONS PUBLISHED'
