#!/usr/bin/env bash
set -euo pipefail; umask 022
R=/moosefs/erikg/fgfr3-tacc3; W=$R/indexes/syng/hprc-r2-four-k31-v1; M=$R/results/dna-syng-v1/methods
[[ $(findmnt -n -o TARGET -T "$R") == /moosefs ]]; export TMPDIR=$R/scratch/dna-syng-v1/public RAYON_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$W"; exec 9>atlas.lock; flock -n 9; if [[ -e atlas ]]; then (cd atlas; sha256sum --quiet -c files.sha256); echo 'Validated prior atlas, not repeating'; exit; fi
(cd graph; sha256sum --quiet -c files.sha256); (cd inputs; sha256sum --quiet -c files.sha256)
read -r bin < "$M/atlas-path.txt"; python3 -B - "$bin" "$M/fixture.json" <<'PY'
import sys,hashlib,json
from pathlib import Path
assert hashlib.sha256(Path(sys.argv[1]).read_bytes()).hexdigest()==json.loads(Path(sys.argv[2]).read_text())['atlas_binary_sha256']
PY
s=$(mktemp -d "$W/.atlas.XXXXXXXX"); chmod 0755 "$s"; /usr/bin/time -v -o "$s/time.txt" "$bin" graph/pan inputs/paths.fa "$s/lookup" > "$s/adapter.log" 2>&1
sha256sum graph/files.sha256 inputs/files.sha256 "$bin" "$M/fixture.json" > "$s/lookup/binding.sha256"; cp "$s/"{time.txt,adapter.log} "$s/lookup/"; (cd "$s/lookup"; sha256sum node.u64 slot.i32 axis* paths.tsv layout binding.sha256 > files.sha256); mv -T "$s/lookup" atlas; echo 'DNA SYNG FOUR-AXIS LOOKUP READY'
