#!/usr/bin/env bash
# Compile the small read-only adapter against the private, pinned impg build artifacts.
set -euo pipefail; umask 022
R=${PROJECT_ROOT:-/moosefs/erikg/fgfr3-tacc3}; [[ $(findmnt -n -o TARGET -T "$R") == /moosefs ]]
rev=7ba9a30b9a388f5a54bbbff830bd79b5a524abd4
D=$R/scratch/cargo-isolated-$rev/release; T=$R/tools/fusion-census-v1; src=$(realpath "$(dirname "$0")/census_walk.rs")
mkdir -p "$T" "$R/scratch/fusion-census-v1"; export TMPDIR=$R/scratch/fusion-census-v1; cd "$T"; exec 9>.compile.lock; flock 9
(cd "$R/tools/impg-$rev"; sha256sum --quiet -c tool.sha256; grep -Fxq "impg $rev" trees.txt)
shopt -s nullglob; libs=("$D"/deps/libimpg-*.rlib); [[ ${#libs[@]} == 1 ]] || { echo 'Run build_pinned_impg.sh with isolated artifacts, or disambiguate pinned rlib' >&2; exit 1; }
args=(-L "dependency=$D/deps" -L "native=$HOME/.local/lib"); while IFS= read -r line; do p=${line#native=}; [[ $p == /* && -d $p ]] && args+=(-L "native=$p"); done < <(grep -hs '^cargo:rustc-link-search=' "$D"/build/*/output | cut -d= -f2- | sort -u)
rustc --edition=2021 -O -C codegen-units=1 "${args[@]}" --extern "impg=${libs[0]}" "$src" -o census-walk.part
mv census-walk{.part,}; sha256sum "$src" "${libs[0]}" census-walk > build.sha256; echo 'CENSUS ADAPTER BUILT'
