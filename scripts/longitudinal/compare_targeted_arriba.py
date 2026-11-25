#!/usr/bin/env python3
"""Post-freeze comparison ONLY of FGFR3/TACC3 in the specified contributed Arriba tables. No new discovery or cross-pipeline vote merging."""
import csv, hashlib, json, re
from pathlib import Path
from export_targeted_timeline import R,O,src_labels,fmt,put

def main():
    assert (O/'internal-handoff-v1/longitudinal_targeted_v1.json').exists();root=R/'raw/contributed/will-gibson';pinned={r['path']:int(r['bytes']) for r in csv.DictReader((R/'manifests/files.tsv').open(),delimiter='\t')};out={}
    for name,(date,site) in src_labels.items():
        sample='BG_'+date.replace('-','') if name.startswith('BG_') else 'E023_'+name.split('_')[-1];g=('bostongene-ffpe' if name.startswith('BG_') else 'personalis-frozen');d=root/g/'arriba'/sample;item={};out[name]=item
        for mode,suffix in [('retained',''),('discarded','_discarded')]:
            p=d/(sample+'_fusions'+suffix+'.tsv');rel=p.relative_to(R/'raw').as_posix()
            if rel not in pinned:item[mode]=None;continue
            assert p.stat().st_size==pinned[rel];hits=[];h=hashlib.sha256()
            with p.open('rb') as f:
                header=next(f);h.update(header);fields=header.decode().rstrip('\r\n').split('\t');assert fields[:2]==['#gene1','gene2'];
                for line in f:
                    h.update(line);ab=line.split(b'\t',2)[:2];
                    if not ((b'FGFR3' in ab[0] and b'TACC3' in ab[1]) or (b'TACC3' in ab[0] and b'FGFR3' in ab[1])): continue
                    t=dict(zip(fields,line.decode().rstrip('\n\r').split('\t')));genes=[set(re.findall(r'[A-Za-z0-9_.-]+',t[k])) for k in fields[:2]];
                    if not (('FGFR3' in genes[0] and 'TACC3' in genes[1]) or ('TACC3' in genes[0] and 'FGFR3' in genes[1])):continue
                    hits.append({k:t[k] for k in ['#gene1','gene2','breakpoint1','breakpoint2','split_reads1','split_reads2','discordant_mates','confidence','filters']})
            item[mode]=dict(source_sha256=h.hexdigest(),gene_pair_rows=hits)
    put(O/'internal-handoff-v1/arriba-target-only.json',fmt(dict(scope='One contributed Arriba series on the same read sets, gene pair rows only. Counts and coordinate representations are caller-specific, not exact-bridge validation. No record is not a biological negative. null means table unavailable.',results=out)));print('contributed retained/discarded gene-pair rows',[(name,[len(x['gene_pair_rows']) if x is not None else None for x in item.values()]) for name,item in out.items()])
if __name__=='__main__':main()
