#!/usr/bin/env bash
# Compile a small adapter to the pinned native graph library. No fetches, no edits to impg.
set -euo pipefail; umask 022
R=/moosefs/erikg/fgfr3-tacc3; [[ $(findmnt -n -o TARGET -T "$R") == /moosefs ]]
rev=7ba9a30b9a388f5a54bbbff830bd79b5a524abd4; T=$R/tools/impg-$rev; D=$R/scratch/cargo-isolated-$rev/release
export TMPDIR=$R/scratch/dna-syng-v1/public; mkdir -p "$TMPDIR"; (cd "$T"; sha256sum --quiet -c tool.sha256; grep -Fxq "impg $rev" trees.txt)
S=$(realpath "$(dirname "$0")"); which_tool=${1:?atlas or scan}; case $which_tool in atlas) deps=(impg);; scan) deps=(memmap2 rayon);; *) exit 1;; esac
h=$(sha256sum "$S/$which_tool.rs" "$S/word.rs" "$S/build_tool.sh" | sha256sum | cut -c1-24); w=$R/tools/dna-syng-v1/$which_tool-$h; mkdir -p "$w"; cd "$w"; exec 9>.lock; flock 9
if [[ -f files.sha256 ]]; then sha256sum --quiet -c files.sha256; printf '%s\n' "$w/$which_tool"; exit 0; fi
shopt -s nullglob; libs=(); args=(-L "dependency=$D/deps" -L "native=$HOME/.local/lib"); for dep in "${deps[@]}"; do x=("$D"/deps/lib"$dep"-*.rlib); [[ ${#x[@]} == 1 ]]; libs+=("${x[0]}"); args+=(--extern "$dep=${x[0]}"); done
while IFS= read -r r; do p=${r#native=}; [[ $p == /* && -d $p ]] && args+=(-L "native=$p"); done < <(grep -hs '^cargo:rustc-link-search=' "$D"/build/*/output | cut -d= -f2- | sort -u)
rustc --edition=2021 -O -C codegen-units=1 "${args[@]}" "$S/$which_tool.rs" -o "$which_tool.part"; mv -T "$which_tool"{.part,};sha256sum "$which_tool" "$S/$which_tool.rs" "$S/word.rs" "${libs[@]}" > files.sha256; printf '%s\n' "$w/$which_tool"
