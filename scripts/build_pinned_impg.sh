#!/usr/bin/env bash
# Build a private copy from exact upstream trees without touching shared worktrees or binaries.
set -euo pipefail; umask 022
R=${PROJECT_ROOT:-/moosefs/erikg/fgfr3-tacc3}; repo=${IMPG_REPO:-/home/erikg/impg}; commit=7ba9a30b9a388f5a54bbbff830bd79b5a524abd4
[[ $(findmnt -n -o TARGET -T "$R") == /moosefs ]]; D=$R/tools/impg-$commit; export TMPDIR=$R/scratch/isoseq-syng CARGO_TARGET_DIR=$R/scratch/cargo-isolated-$commit CARGO_BUILD_JOBS=12 CMAKE_BUILD_PARALLEL_LEVEL=8 MAKEFLAGS=-j1
mkdir -p "$D/src" "$TMPDIR" "$CARGO_TARGET_DIR"; cd "$D"; exec 9>build.lock; flock -n 9; if [[ -x bin/impg && -s tool.sha256 ]]; then sha256sum -c tool.sha256; exit; fi
git -C "$repo" archive "$commit" | tar -x -C src; printf 'impg %s\n' "$commit" > trees.txt
for sub in vendor/syng vendor/gfaffix; do
  ref=$(git -C "$repo" rev-parse "$commit:$sub"); echo "$sub $ref" >> trees.txt; mkdir -p "src/$sub"; git -C "$repo/$sub" archive "$ref" | tar -x -C "src/$sub"
done
# Some native dependencies run `make clean all` *inside their source directory*. Materialize
# pristine private sources from a copy of the offline object/cache stores, never shared checkouts.
cache=${CARGO_CACHE_SOURCE:-$HOME/.cargo}; export CARGO_HOME=$R/scratch/cargo-home-$commit
mkdir -p "$CARGO_HOME/git" "$CARGO_HOME/registry"
for kind in git/db registry/index registry/cache; do
  if [[ ! -d "$CARGO_HOME/$kind" ]]; then cp -R "$cache/$kind" "$CARGO_HOME/$kind.part"; mv "$CARGO_HOME/$kind.part" "$CARGO_HOME/$kind"; fi
done
# Cargo doesn't cache every nested submodule as its own bare repo (notably spoa).
# Copy the already materialized locked git checkouts, including their nested sources.
if [[ ! -e "$CARGO_HOME/.locked-checkouts-ready" ]]; then
  python3 -B - "$cache" "$CARGO_HOME" <<'PY'
import sys,tomllib,subprocess
from pathlib import Path
src,dst=map(Path,sys.argv[1:]); lock=tomllib.loads(Path('src/Cargo.lock').read_text()); revs={p['source'].rsplit('#',1)[-1] for p in lock['package'] if p.get('source','').startswith('git+')}
for rev in sorted(revs):
 paths=list((src/'git/checkouts').glob('*/'+rev[:7])); assert paths,rev
 for p in paths:
  target=dst/p.relative_to(src);target.mkdir(parents=True,exist_ok=True);subprocess.run(['rsync','-rlt','--exclude=/target/',str(p)+'/',str(target)+'/'],check=True)
PY
  touch "$CARGO_HOME/.locked-checkouts-ready"
fi
# wfmash is a compiled dependency even though syng does not run it. On this host the
# htslib and jemalloc development headers and unversioned linker names live in ~/.local.
prefix=${NATIVE_PREFIX:-$HOME/.local}; test -f "$prefix/include/htslib/faidx.h"
export CPATH="$prefix/include${CPATH:+:$CPATH}" LIBRARY_PATH="$prefix/lib${LIBRARY_PATH:+:$LIBRARY_PATH}" PKG_CONFIG_PATH="$prefix/lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
# Also cap scheduler affinity for CMake/make helpers that ignore the Cargo jobserver.
cpuset=$(python3 -B -c 'import os; print(",".join(map(str,sorted(os.sched_getaffinity(0))[:16])))')
(cd src; taskset -c "$cpuset" cargo build --release --locked --offline -j 12 --bin impg) > cargo.log 2>&1 || { tail -50 cargo.log >&2; exit 1; }
mkdir -p bin; install -m755 "$CARGO_TARGET_DIR/release/impg" bin/impg; sha256sum bin/impg > tool.sha256; bin/impg --version; echo 'PINNED IMPG BUILT'
