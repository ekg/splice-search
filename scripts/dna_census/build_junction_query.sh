#!/usr/bin/env bash
# Build the junction-query feature worktree, never replace the frozen census binary.
set -euo pipefail; umask 022
R=/moosefs/erikg/fgfr3-tacc3; pin=7ba9a30b9a388f5a54bbbff830bd79b5a524abd4
[[ $(findmnt -n -o TARGET -T "$R") == /moosefs ]]
D=$R/tools/impg-junction-query-v1
export TMPDIR=$R/scratch/junction-query-public-v2 CARGO_HOME=$R/scratch/cargo-home-$pin CARGO_TARGET_DIR=$R/scratch/cargo-isolated-$pin
export CARGO_BUILD_JOBS=8 CMAKE_BUILD_PARALLEL_LEVEL=4 MAKEFLAGS=-j1 CPATH=$HOME/.local/include LIBRARY_PATH=$HOME/.local/lib PKG_CONFIG_PATH=$HOME/.local/lib/pkgconfig OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=4
cd "$D/src"
taskset -c 0-11 cargo build --locked --offline --release -j8 --bin impg
install -d -m 0755 "$D/bin"; install -m 0755 "$CARGO_TARGET_DIR/release/impg" "$D/bin/impg.part"; mv -T "$D/bin/impg.part" "$D/bin/impg"
"$D/bin/impg" junction-query --help; sha256sum "$D/bin/impg"
