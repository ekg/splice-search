#!/usr/bin/env bash
# Compile only the read-only adapter; do not change upstream impg, its install or its old graph.
set -euo pipefail; umask 022
R=/moosefs/erikg/fgfr3-tacc3; rev=7ba9a30b9a388f5a54bbbff830bd79b5a524abd4
T=$R/tools/rna-discovery-v2; D=$R/scratch/cargo-isolated-$rev/release
export TMPDIR=$R/scratch/longitudinal-v1/host-private/rna-discovery-v2
[[ $(findmnt -n -o TARGET -T "$R") == /moosefs ]]; mkdir -p "$T"; exec 9>"$T/build.lock"; flock -n 9
src=$(realpath "$(dirname "$0")/full_walk.rs"); lib=$D/deps/libimpg-2c9b9e4b650d6de9.rlib
[[ $(sha256sum "$lib"|cut -d' ' -f1) == a2b01a346813126e4b47e2755ae97912c91b8959a943f99f25ae506f06f08225 ]]
args=(-L "dependency=$D/deps" -L "native=$HOME/.local/lib"); while IFS= read -r line; do p=${line#native=}; [[ $p == /* && -d $p ]] && args+=(-L "native=$p"); done < <(grep -hs '^cargo:rustc-link-search=' "$D"/build/*/output | cut -d= -f2- | sort -u)
cd "$T"; if [[ -e build.sha256 ]]; then sha256sum --quiet -c build.sha256; exit; fi
rustc --edition=2021 -O -C codegen-units=1 "${args[@]}" --extern "impg=$lib" "$src" -o full-walk.part; mv -T full-walk{.part,}; sha256sum "$src" "$lib" full-walk > build.part; mv -T build{.part,.sha256}
