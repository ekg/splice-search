#!/usr/bin/env python3
"""Targeted DNA test of breakpoints nominated by an outside caller table.

Hypothesis-driven, not a discovery scan: the breakpoints come from the contributed Arriba
tables, which were read only after the RNA models were frozen. For each nominated pair we look
in the original April tumour and matched-blood BAMs for supplementary alignments and discordant
mates joining the two windows, check the clipped read bases against the partner reference, and
count distinct templates. Absence here is absence at these breakpoints only.
"""
from collections import Counter, defaultdict
import fcntl
import json
import os
from pathlib import Path
import re
import subprocess
import sys

HERE=Path(__file__).resolve().parent; REPO=HERE.parents[1]
sys.path.insert(0,str(HERE));sys.path.insert(0,str(REPO/'scripts'))
from splice_atlas.build import H,O,R,j,put,sha,unit

WGS=R/'raw/Signios 100x WGS on tumor fresh-frozen and 100x WGS on PBMC as well as long read RNA-seq./100x WGS (tumor + PBMC) P2011013/BAM'
BAMS={'T':WGS/'KH013-Frozen.recaled.bam','N':WGS/'Kernis2-Blood.recaled.bam'}
CALLER=R/'raw/contributed/will-gibson'
REF=R/'indexes/syng/chm13-grch38-flnc-v1/inputs/references.fa'
REF_FAI=H/'targeted-dna-ref/references.fa'
PAD=600;MIN_CLIP=20
PAIRS=[('C19orf47','ZNF227'),('PHF8','EXOC4')]
CIG=re.compile(r'(\d+)([MIDNSHP=X])')


def rc(s):return s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]


def window(chrom,start,end):
    out=subprocess.run(['samtools','faidx',str(REF_FAI),f'GRCh38#0#{chrom}:{start}-{end}'],capture_output=True,text=True)
    assert out.returncode==0,'faidx failed for '+chrom+': '+out.stderr[:120]
    return ''.join(l.strip() for l in out.stdout.splitlines() if not l.startswith('>')).upper()


def breakpoints():
    rows=[]
    for f in sorted(CALLER.rglob('*fusions*.tsv')):
        with f.open(errors='replace') as fh:
            head=fh.readline()
            if 'gene1' not in head:continue
            for line in fh:
                c=line.rstrip('\n').split('\t')
                if len(c)<8:continue
                g={re.sub(r'\(.*','',c[0]),re.sub(r'\(.*','',c[1])}
                if not any(g==set(p) for p in PAIRS):continue
                m1=re.fullmatch(r'(chr[\dXY]+):(\d+)',c[4]);m2=re.fullmatch(r'(chr[\dXY]+):(\d+)',c[5])
                if not(m1 and m2):continue
                rows.append({'library':f.parent.name,'table':f.name,'genes':'-'.join(sorted(g)),
                             'chr1':m1.group(1),'pos1':int(m1.group(2)),'chr2':m2.group(1),'pos2':int(m2.group(2)),
                             'strands':c[2]+'/'+c[3],'split_reads':f'{c[9]}/{c[10]}' if len(c)>10 else '', 'confidence':c[14] if len(c)>14 else ''})
    return rows


def rel_side(pos,end,bp):return 'left' if end<=bp else 'right' if pos>=bp else 'spanning'


def locate(bam,row,pad):
    """Wide pass: which exact interbase pair do supplementary alignments actually join?"""
    w=[(row['chr1'],row['pos1']),(row['chr2'],row['pos2'])]
    regs=[f"{c[3:] if c.startswith('chr') else c}:{max(1,p-pad)}-{p+pad}" for c,p in w]
    q=subprocess.run(['samtools','view','-q','20','-F','3844','-M',str(bam),*regs],capture_output=True,text=True)
    assert q.returncode==0
    near=lambda x,c:abs(x-c)<=pad
    pairs=Counter();templates=set();n=0
    for line in q.stdout.splitlines():
        f=line.split('\t');n+=1
        try:pos=int(f[3])
        except ValueError:continue
        strand='-' if int(f[1])&16 else '+'
        for blk in re.findall(r'SA:Z:([^ \t]+)',line):
            for part in blk.split(';'):
                a=part.split(',')
                if len(a)<4:continue
                c2='chr'+a[0] if not a[0].startswith('chr') else a[0]
                try:qpos=int(a[1])
                except ValueError:continue
                if c2==w[1][0] and near(pos,w[0][1]) and near(qpos,w[1][1]):pairs[(pos,qpos)]+=1;templates.add(f[0])
                elif c2==w[0][0] and near(pos,w[1][1]) and near(qpos,w[0][1]):pairs[(qpos,pos)]+=1;templates.add(f[0])
    return {'records':n,'templates':len(templates),'top_pairs':pairs.most_common(5)}


def scan(bam,row,pad=PAD):
    w=[(row['chr1'],row['pos1']),(row['chr2'],row['pos2'])]
    # These BAMs name contigs without the 'chr' prefix; a silent mismatch would read nothing.
    regs=[f"{c[3:] if c.startswith('chr') else c}:{max(1,p-pad)}-{p+pad}" for c,p in w]
    p=subprocess.run(['samtools','view','-q','20','-F','3844','-M',str(bam),*regs],capture_output=True,text=True)
    assert p.returncode==0,'samtools view failed'
    split=set();pair=set();classes=Counter();clips=[]
    for line in p.stdout.splitlines():
        f=line.split('\t')
        if len(f)<11:continue
        try:flag=int(f[1]);pos=int(f[3])-1
        except ValueError:continue
        chrom='chr'+f[2] if not f[2].startswith('chr') else f[2]
        end=pos+sum(int(n) for n,op in CIG.findall(f[5]) if op in 'M=X')
        i=next((k for k,(c,bb) in enumerate(w) if c==chrom and abs(pos-bb)<=pad),None)
        if i is None:continue
        oc,ob=w[1-i];name=f[0];strand='-' if flag&16 else '+';s=rel_side(pos,end,w[i][1])
        for sa in re.findall(r'SA:Z:([^ \t]+)',line):
            for part in sa.split(';'):
                a=part.split(',')
                if len(a)<6:continue
                if ('chr'+a[0] if not a[0].startswith('chr') else a[0])==oc and abs(int(a[1])-1-ob)<=pad:
                    split.add(name);classes[(strand,s,a[2],'split')]+=1
                    ops=CIG.findall(f[5])
                    for idx,(n,op) in ((0,ops[0]),(len(ops)-1,ops[-1])) if ops else ():
                        if op in 'SH' and int(n)>=MIN_CLIP:
                            clips.append(f[9][:int(n)] if idx==0 else f[9][-int(n):])
        rn=f[6]
        if rn!='*':
            rchrom=chrom if rn=='=' else ('chr'+rn if not rn.startswith('chr') else rn)
            try:pnext=int(f[7])-1
            except ValueError:pnext=-1
            if rchrom==oc and abs(pnext-ob)<=pad:
                pair.add(name);classes[(strand,s,'mate','pair')]+=1
    return {'records_in_windows':len([1 for _ in p.stdout.splitlines()]),'split_templates':len(split),'pair_templates':len(pair),'union_templates':len(split|pair),'classes':{f'{a}|{b}|{c}|{d}':n for (a,b,c,d),n in classes.most_common()},'clips':clips}


def main():
    assert __debug__ and os.environ['TMPDIR']==str(H);os.umask(0o077)
    lock=(H/'splice-search-targeted-dna.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    tables=sorted(CALLER.rglob('*fusions*.tsv'))
    cfg={'bams':{k:[v.name,v.stat().st_size] for k,v in BAMS.items()},'reference':sha(REF),'reference_fai_contigs':len((REF_FAI.parent/'references.fa.fai').read_text().splitlines()),'caller_tables':{str(p.relative_to(CALLER)):sha(p) for p in tables},'code':sha(__file__),'pad_bp':PAD,'min_clip':MIN_CLIP,'pairs':PAIRS,
         'scope':'targeted re-look at caller-nominated breakpoints in the original April WGS; not a genome-wide scan and not a revision of any DNA tier'}
    launch=O/('splice-search-targeted-dna-launch-'+cfg['code'][:16]+'.json');put(launch,cfg,0o644)
    rows=breakpoints();assert rows
    def work(d):
        out=[]
        for r in rows:
            partner=window(r['chr2'],max(1,r['pos2']-PAD),r['pos2']+PAD)
            for role,bam in BAMS.items():
                res=scan(bam,r);clips=res.pop('clips')
                assert res['records_in_windows']>0,'no records read: check contig naming'
                ok=sum(1 for c in clips if len(c)>=MIN_CLIP and (c.upper() in partner or rc(c.upper()) in partner))
                out.append({**r,'role':role,**res,'clips_checked':len(clips),'clips_matching_partner_reference':ok})
        with (d/'targeted.json').open('w') as f:json.dump(out,f,indent=1)
        # Stage 2: refine the pair actually present in this specimen, then re-test both roles there.
        tgt=next(r for r in rows if r['genes']=='C19orf47-ZNF227')
        loc=locate(BAMS['T'],tgt,50_000)
        refined={**tgt,'chr1':tgt['chr1'],'pos1':loc['top_pairs'][0][0][0],'chr2':tgt['chr2'],'pos2':loc['top_pairs'][0][0][1],'table':'refined from this specimen'}
        ref_out=[]
        for role,bam in BAMS.items():
            partner=window(refined['chr2'],max(1,refined['pos2']-PAD),refined['pos2']+PAD)
            res=scan(bam,refined);clips=res.pop('clips')
            ok=sum(1 for c in clips if len(c)>=MIN_CLIP and (c.upper() in partner or rc(c.upper()) in partner))
            ref_out.append({**refined,'role':role,**res,'clips_checked':len(clips),'clips_matching_partner_reference':ok})
        with (d/'refined.json').open('w') as f:json.dump({'locate':loc,'observations':ref_out},f,indent=1)
        return {'distinct_breakpoint_pairs':len({(r['genes'],r['chr1'],r['pos1'],r['chr2'],r['pos2']) for r in out}),'observations':len(out),
                'tumour_with_split':sum(1 for r in out if r['role']=='T' and r['split_templates']),'tumour_with_pair':sum(1 for r in out if r['role']=='T' and r['pair_templates']),
                'normal_with_split':sum(1 for r in out if r['role']=='N' and r['split_templates']),'normal_with_pair':sum(1 for r in out if r['role']=='N' and r['pair_templates']),
                'records_in_windows':sum(r['records_in_windows'] for r in out),'clips_checked':sum(r['clips_checked'] for r in out),'clips_verified':sum(r['clips_matching_partner_reference'] for r in out),
                'refined_pair_from_tumour_data':f"{loc['top_pairs'][0][0][0]}-{loc['top_pairs'][0][0][1]}",
                'refined_wide_pass':{'records':loc['records'],'templates':loc['templates'],'top_pairs':loc['top_pairs'][:3]},
                'refined':{r['role']:{'split':r['split_templates'],'pair':r['pair_templates'],'union':r['union_templates'],'clips_checked':r['clips_checked'],'clips_verified':r['clips_matching_partner_reference']} for r in ref_out},
                'per_observation':{f"{r['genes']} {r['chr1']}:{r['pos1']}->{r['chr2']}:{r['pos2']} {r['role']}":{'split':r['split_templates'],'pair':r['pair_templates'],'union':r['union_templates'],'clips_verified':r['clips_matching_partner_reference']} for r in out}}
    u=unit('splice-search-targeted-dna-v1',cfg,work)
    put(O/'splice-search-targeted-dna.json',{'configuration':sha(launch),'private_seal_sha256':sha(H/'splice-search-targeted-dna-v1'/'seal.json'),'tables':u['files'],**u['checks']},0o644)
    print('TARGETED DNA CHECK SEALED',flush=True)


if __name__=='__main__':main()
