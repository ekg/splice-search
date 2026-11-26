#!/usr/bin/env bash
# Public-only reference substrate for a bounded paired DNA breakend pilot. No patient reads in this index.
set -euo pipefail; umask 022; export LC_ALL=C
R=/moosefs/erikg/fgfr3-tacc3
[[ $(findmnt -n -o TARGET -T "$R") == /moosefs ]]
export TMPDIR=$R/scratch/dna-syng-v1/public RAYON_NUM_THREADS=16 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
W=$R/indexes/syng/hprc-r2-four-k31-v1; mkdir -p "$W" "$TMPDIR"; cd "$W"; exec 9>build.lock; flock -n 9
rev=7ba9a30b9a388f5a54bbbff830bd79b5a524abd4; T=$R/tools/impg-$rev; I=$T/bin/impg
(cd "$T"; sha256sum -c tool.sha256; grep -Fxq "impg $rev" trees.txt)
# Pin the source AGC, not a legacy syng dictionary. Do not rewrite an existing graph.
A=$R/indexes/syng/HPRC_r2_assemblies_0.6.1.agc; apin=e9b417e4ea49a18009d522e33444f57b7c09773ff9ec0d5ecb942e282f5eba56; AG=/home/erikg/agc/bin/agc
log(){ printf '%s %s\n' "$(date -u +%FT%TZ)" "$*" | tee -a build.log; }
trap 'log "FAILED line $LINENO; inspect partials before any restart"' ERR
if [[ -e graph ]]; then (cd graph; sha256sum --quiet -c files.sha256); log 'Already published, receipt verified'; exit; fi
freebytes=$(df --output=avail -B1 "$R" | tail -1); (( freebytes > 137438953472 )) || { echo 'Insufficient shared free space at preflight' >&2; exit 1; }
if [[ ! -f $A ]]; then src=/home/erikg/hprcv2/HPRC_r2_assemblies_0.6.1.agc; cp "$src" "$A.part"; echo "$apin  $A.part" | sha256sum -c -; mv -Tn "$A.part" "$A"; fi
echo "$apin  $A" | sha256sum -c -
sets=(GCA_000001405.15_GRCh38_no_alt_analysis_set.PanSN chm13v2.0_maskedY_rCRS.fa.PanSN HG00097_hap1_hprc_r2_v1.0.1 HG00097_hap2_hprc_r2_v1.0.1)
mkdir -p inputs; "$AG" listset "$A" > inputs/all-sets.txt; for s in "${sets[@]}"; do grep -Fxq "$s" inputs/all-sets.txt; done
printf '%s\n' "${sets[@]}" > inputs/selected.txt
if [[ ! -e inputs/paths.fa ]]; then log 'Extracting four complete public genome sets'; "$AG" getset -t 6 -l 80 -o inputs/paths.fa.part "$A" "${sets[@]}"; mv -T inputs/paths.fa{.part,}; fi
samtools faidx --fai-idx inputs/paths.fa.fai.part inputs/paths.fa 2>inputs/faidx.log; [[ ! -s inputs/faidx.log ]]; mv -T inputs/paths.fa.fai{.part,}
python3 -B - <<'PY'
import collections,json,pathlib
p=pathlib.Path('inputs'); names={}; stats=collections.defaultdict(list)
for row in (p/'paths.fa.fai').read_text().splitlines():
 n,s,*_=row.split('\t'); sample,hap,ctg=n.split('#'); assert n not in names and ctg; names[n]=int(s); stats[sample+'#'+hap].append(int(s))
assert set(stats)=={'CHM13#0','GRCh38#0','HG00097#1','HG00097#2'} and len(stats['CHM13#0'])==25 and len(stats['GRCh38#0'])==195
assert names['GRCh38#0#chr4']==190214555 and names['CHM13#0#chr4']==193574945 and all(2_500_000_000<sum(v)<3_600_000_000 for v in stats.values())
(p/'path-counts.json').write_text(json.dumps({k:{'paths':len(v),'bases':sum(v)} for k,v in sorted(stats.items())},indent=2)+'\n')
PY
(cd inputs; sha256sum paths.fa paths.fa.fai selected.txt path-counts.json > files.sha256)
s=$(mktemp -d "$W/.build.XXXXXXXX"); chmod 755 "$s"; log 'Building fresh metadata-v2 SYNG, k31 s8 seed7; 16 compute threads'
/usr/bin/time -v -o "$s/time.txt" "$I" syng -v 0 -t 16 --syncmer-length 31 --smer-length 8 --syncmer-seed 7 --position-sample-rate 256 -f inputs/paths.fa -o "$s/pan" > "$s/impg.log" 2>&1
python3 -B - "$s" <<'PY'
import json,pathlib,sys
s=pathlib.Path(sys.argv[1]);f=pathlib.Path('inputs/paths.fa.fai'); a=[r.split('\t')[:2] for r in f.read_text().splitlines()];b=[r.split('\t') for r in (s/'pan.syng.names').read_text().splitlines()];assert len(a)==len(b) and all(y[0]==str(i) and x==y[1:3] for i,(x,y) in enumerate(zip(a,b)))
m=dict(r.split('\t') for r in (s/'pan.syng.meta').read_text().splitlines() if r and not r.startswith('#')); assert (m['version'],m['syncmer_length'],m['smer_length'],m['syncmer_seed'])==('2','31','8','7')
assert all((s/('pan.'+k)).stat().st_size>0 for k in ('1khash','1gbwt','syng.spos','syng.pstep'))
(s/'validation.json').write_text(json.dumps({'public_paths_in_input_order':len(a),'no_syncmer_paths':sum(int(y[5])==0 for y in b),'metadata':m,'contains_patient_reads':False},indent=2)+'\n')
PY
{ echo "source_AGC_sha256 $apin"; sha256sum "$I" "$AG"; } > "$s/tools-and-source.txt"
(cd "$s"; sha256sum pan.* validation.json tools-and-source.txt > files.sha256); mv -T "$s" graph; log 'DNA SYNG PUBLIC PANEL READY (subset, not full HPRC)'
