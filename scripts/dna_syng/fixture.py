#!/usr/bin/env python3
"""End-to-end public sequence + SYNG + stream fixture, no patient input."""
import csv, hashlib, json, os, random, subprocess as sp, sys, tempfile
from pathlib import Path
R=Path('/moosefs/erikg/fgfr3-tacc3'); I=R/'tools/impg-7ba9a30b9a388f5a54bbbff830bd79b5a524abd4/bin/impg'
rc=lambda s:s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def run(atlas,scan,work):
    rng=random.Random(731709);dna=lambda n:''.join(rng.choice('ACGT') for _ in range(n));a=dna(36000);b=dna(36000);b=b[:26000]+a[26000:26500]+b[26500:]
    refs={'GRCh38#0':(a,b),'CHM13#0':(a,b),'HG00097#1':(a[:15000]+b[14800:],b[:14800]+a[15000:]),'HG00097#2':(a,b)}
    fa=work/'fixture.fa';fa.write_text(''.join(f'>{axis}#chr{i}\n{seq}\n' for axis,seqs in refs.items() for i,seq in enumerate(seqs,1)))
    sp.run(['samtools','faidx',fa],check=True);sp.run([I,'syng','-v','0','-t','2','--syncmer-length','31','--smer-length','8','--syncmer-seed','7','-f',fa,'-o',work/'pan'],check=True);sp.run([atlas,work/'pan',fa,work/'atlas'],check=True)
    rows=[]
    def single(name,s,qual=None):rows.append(('S',name,'1',s,qual or 'I'*len(s)))
    def pair(name,s,t):rows.append(('P',name,s,'I'*len(s),t,'I'*len(t)))
    trans=a[5925:6000]+b[8000:8075];single('trans',trans);single('transRC',rc(trans));single('backtrack',a[8925:9000]+a[3000:3075]);single('forwardgap',a[2925:3000]+a[9000:9075]);single('flip',a[5925:6000]+rc(a[8500:8575]));single('panelOrdinary',a[14925:15000]+b[14800:14875]);single('normal',a[3700:3850]);single('paralog',a[26120:26195]+b[8000:8075]);single('noQuality',trans,'!'*150);single('onlyShort',a[5980:6000]+b[8000:8130]);single('tooShort','A'*28);single('separateA',a[5900:6050]);single('separateB',b[7900:8050]);single('unknowns','N'*150);pair('pairCross',a[4150:4300],rc(b[7100:7250]));pair('pairFR',a[4000:4150],rc(a[4260:4410]));pair('pairOut',rc(a[4000:4150]),a[4300:4450])
    data=''.join('\t'.join(q)+'\n' for q in rows);sp.run([scan,work/'atlas',work/'scan'],input=data,text=True,check=True);obs=list(csv.DictReader((work/'scan/observations.tsv').open(),delimiter='\t'));d={r['template']:r for r in obs}; assert len(d)==len(obs)
    expected={'trans':'trans','transRC':'trans','backtrack':'cis_backtrack','forwardgap':'cis_skip','flip':'cis_flip','panelOrdinary':'trans','pairCross':'pair_trans','pairOut':'pair_cis_discordant'}
    assert {k:r['class'] for k,r in d.items()}==expected, {k:r['class'] for k,r in d.items()};assert {k for k,r in d.items() if r['status']!='review'}=={'panelOrdinary'}
    for name in ('trans','transRC'):
        r=d[name]; arms={r[f'path{i}'].rsplit('#',1)[1]:(r[f'side{i}'],int(r[f'inner{i}'])) for i in (1,2)};assert arms['chr1'][0]=='L' and arms['chr2'][0]=='R' and abs(arms['chr1'][1]-6000)<=35 and abs(arms['chr2'][1]-8000)<=35
    qc=dict(s.split('\t') for s in (work/'scan/counts.tsv').read_text().splitlines());assert int(qc['fragments_or_single_records'])==len(rows) and int(qc['complete_pairs'])==3
    rec=dict(fixture_sha256=sha(__file__),atlas_binary_sha256=sha(atlas),scan_binary_sha256=sha(scan),synthetic_fragments_or_single_records=len(rows),observations=expected,ordinary_panel_veto='panelOrdinary',source='synthetic only; no measured clinical sensitivity')
    (work/'fixture.json').write_text(json.dumps(rec,indent=2)+'\n');return rec
if __name__=='__main__':
    p=Path(os.environ['TMPDIR']);assert p.is_relative_to(R/'scratch');w=Path(tempfile.mkdtemp(prefix='graph-fixture-',dir=p));print('Fixture directory:',w,flush=True);run(Path(sys.argv[1]),Path(sys.argv[2]),w);print('DNA GRAPH FIXTURE PASS',w/'fixture.json',flush=True)
