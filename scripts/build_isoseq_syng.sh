#!/usr/bin/env bash
# One whole-reference + molecule-resolved transcript graph. Run with bash.
set -euo pipefail
umask 022
export LC_ALL=C
R=${PROJECT_ROOT:-/moosefs/erikg/fgfr3-tacc3}
[[ $(findmnt -n -o TARGET -T "$R") == /moosefs ]] || { echo 'Refusing non-MooseFS work directory' >&2; exit 1; }
W=$R/indexes/syng/chm13-grch38-flnc-v1
export TMPDIR=$R/scratch/isoseq-syng RAYON_NUM_THREADS=24 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p "$W/inputs" "$TMPDIR"; cd "$W"; exec 8>build.lock; flock -n 8 || exit 1
A=${HPRC2_AGC:-/home/erikg/hprcv2/HPRC_r2_assemblies_0.6.1.agc}; AG=${AGC:-/home/erikg/agc/bin/agc}; IMPG=${IMPG:-$R/tools/impg-7ba9a30b9a388f5a54bbbff830bd79b5a524abd4/bin/impg}; [[ -x $IMPG ]] || { echo 'Build the pinned impg first.' >&2; exit 1; }
C=chm13v2.0_maskedY_rCRS.fa.PanSN; G=GCA_000001405.15_GRCh38_no_alt_analysis_set.PanSN
P=CDC001_AprFemur_FLNC; export P
stamp() { printf '%s %s\n' "$(date -u +%FT%TZ)" "$*" | tee -a build.log; }
trap 'stamp "FAILED at line $LINENO; partial outputs are not a published index"' ERR
[[ ! -e graph ]] || { echo 'Published graph already exists; not replacing it.'; exit 0; }
BAM=$(python3 -B - "$R" <<'PY'
import csv, sys
from pathlib import Path
r=Path(sys.argv[1]); rows=list(csv.DictReader((r/'manifests/files.tsv').open(),delimiter='\t')); hit,=[x for x in rows if x['path'].endswith('/Isoseq_Analysis_Results/flnc.bam')]; p=r/'raw'/hit['path']; assert p.stat().st_size==int(hit['bytes']); assert any(a['path']==hit['path'] and a['bytes']==hit['bytes'] for a in csv.DictReader((r/'manifests/mirror-receipts.tsv').open(),delimiter='\t')); print(p)
PY
)
"$AG" listset "$A" > inputs/agc-samples.txt
grep -Fxq "$C" inputs/agc-samples.txt; grep -Fxq "$G" inputs/agc-samples.txt
"$AG" listctg "$A" "$C" "$G" > inputs/agc-contigs.txt
{ printf 'AGC\t%s\nCHM13\t%s\nGRCh38\t%s\npublic_FLNC\t%s\n' "$A" "$C" "$G" "$BAM"; "$IMPG" --version; samtools --version-only; sha256sum "$IMPG"; } > inputs/provenance.txt
if [[ ! -s inputs/source.sha256 ]]; then sha256sum "$A" "$BAM" > inputs/source.sha256.part; mv inputs/source.sha256{.part,}; fi
if [[ ! -s inputs/references.fa ]]; then
  stamp 'Extracting the two whole AGC sets (including GRCh38 unplaced contigs)'; "$AG" getset -t 8 -l 80 -o inputs/references.fa.part "$A" "$C" "$G"; mv inputs/references.fa{.part,}
fi
if [[ ! -s inputs/flnc.fa ]]; then
  stamp 'Writing individual primary FLNC reads, preserving PacBio QNAME after the namespace'; samtools quickcheck -u "$BAM"
  samtools fasta -F 0x900 -n -@ 6 "$BAM" | awk -v p="$P#0#" '/^>/{sub(/^>/, ">" p)} {print}' > inputs/flnc.fa.part
  mv inputs/flnc.fa{.part,}
fi
if [[ ! -s inputs/primary-count.txt ]]; then samtools view -@ 6 -c -F 0x900 "$BAM" > inputs/primary-count.txt.part; mv inputs/primary-count.txt{.part,}; fi
if [[ ! -s inputs/paths.fa ]]; then cat inputs/references.fa inputs/flnc.fa > inputs/paths.fa.part; mv inputs/paths.fa{.part,}; fi
if [[ ! -s inputs/paths.fa.fai || inputs/paths.fa -nt inputs/paths.fa.fai ]]; then
  samtools faidx --fai-idx inputs/paths.fa.fai.part inputs/paths.fa 2>inputs/faidx.log; [[ ! -s inputs/faidx.log ]] || { echo 'Unexpected faidx diagnostics; check for duplicate IDs.' >&2; exit 1; }; mv inputs/paths.fa.fai{.part,}
fi
python3 -B - <<'PY'
from pathlib import Path
import json, os
p=Path('inputs'); ref={l.split()[0] for l in (p/'agc-contigs.txt').read_text().splitlines() if l.startswith(' ')}; reads=bp=0; rlen={}; prefix=os.environ['P']+'#0#'
for l in (p/'paths.fa.fai').open():
 n,k,*_=l.rstrip().split('\t'); k=int(k); assert k>0
 if n.startswith(prefix): reads+=1;bp+=k
 else: assert n in ref and n not in rlen; rlen[n]=k
assert rlen.keys()==ref and rlen['CHM13#0#chr4']==193574945 and rlen['GRCh38#0#chr4']==190214555
assert reads==int((p/'primary-count.txt').read_text()) and reads>0
(p/'path-counts.json').write_text(json.dumps(dict(ref_contigs=len(ref),ref_bases=sum(rlen.values()),flnc_paths=reads,flnc_bases=bp),indent=2)+'\n')
print((p/'path-counts.json').read_text(), flush=True)
PY
stage=$(mktemp -d "$W/.build.XXXXXXXX"); chmod 755 "$stage"; cp inputs/provenance.txt "$stage/provenance.txt"
stamp 'Building whole-reference + FLNC syng, k=63 s=8 seed=7, streaming FASTA; impg -t 24, no per-read debug log'
/usr/bin/time -v -o "$stage/time.txt" "$IMPG" syng -t 24 -v 0 --syncmer-length 63 --smer-length 8 --syncmer-seed 7 --position-sample-rate 256 -f inputs/paths.fa -o "$stage/pan" > "$stage/impg.log" 2>&1
for x in 1gbwt 1khash syng.names syng.meta syng.spos syng.pstep; do test -s "$stage/pan.$x"; done
python3 -B - "$stage" <<'PY'
import sys,json,itertools
from pathlib import Path
s=Path(sys.argv[1]); paths=empty=0
with Path('inputs/paths.fa.fai').open() as f, (s/'pan.syng.names').open() as g, (s/'no-syncmer-paths.tsv').open('w') as z:
 z.write('path\tbases\n')
 for i,(a,b) in enumerate(itertools.zip_longest(f,g)):
  assert a and b; n,l,*_=a.split('\t'); x=b.rstrip().split('\t'); assert int(x[0])==i and x[1:3]==[n,l] and len(x)>=6
  paths+=1
  if int(x[5])==0: empty+=1; z.write(f'{n}\t{l}\n')
(s/'validation.json').write_text(json.dumps(dict(paths_checked_in_input_order=paths,paths_without_syncmers=empty),indent=2)+'\n')
PY
mv -T "$stage" graph
stamp 'GRAPH VALIDATED: graph/pan; all FASTA path names and lengths reconciled'
