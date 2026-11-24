"""Small synthetic checks: no clinical data or downloads needed."""
import csv
import gzip
import io
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from urllib.parse import unquote

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import audit_whole_syng as audit
import isoseq_junction_probes as jp
import prepare_chm13_annotation as ann
import project_isoseq_fusions as pr


class GraphUnits(unittest.TestCase):
    def test_version_and_nonidentical_mt(self):
        lines=['4\trole\t4\tChromosome\tCP.2\t=\tNC.1\tunit\t280\tchr4',
               'MT\trole\tMT\tMt\tCPmt.1\t<>\tna\tunit\t12\tchrM']
        ds=ann.aliases(lines,['  CHM13#0#chr4 CP.2','  CHM13#0#chrM rCRS.1'],{'CHM13#0#chr4':280,'CHM13#0#chrM':12})
        self.assertEqual(ds['NC.1'],ds['CP.2']);self.assertNotIn('CPmt.1',ds);self.assertEqual(ann.gffseq('A#0#b/c'),'A%230%23b%2Fc')

    def test_orientation_and_intervening_bases(self):
        rand=random.Random(12);dna=lambda n:''.join(rand.choices('ACGT',k=n)).encode()
        f,t=dna(260),dna(280);a,b=60,170; ins=b'GGGTCTTAA';q=f[a:a+47]+ins+t[b-49:b];left,right=q[:24],q[-24:]; native=b'A'*17+jp.RC(q)+b'C'*9
        self.assertEqual(jp.bridges(native,left,right),[('-',17,17+len(q),q)])
        self.assertEqual(jp.bridges(f,left,right),[]);self.assertGreater(len(jp.bridges(q+q,left,right)),1)
        for end,x,start in jp.explain(q,f,t,a,b):self.assertEqual(f[a:end]+x+t[start:b],q)

    def test_literal_reference_crosses_chunk_not_path(self):
        # Plus hit crosses a search chunk and FASTA line; minus hit is on b.
        f=io.BytesIO(b'>a\nTCCT\nAGGC\n>b\nTAGG\nATTT\n')
        ix={'a':(8,3,4,5),'b':(8,16,4,5)}
        probes={'cross':b'TCCTA','absent':b'AGGCTAGG'}
        self.assertEqual(list(audit.reference_hits(f,ix,probes,chunk=3)),
                         [('cross','a',0,5,'+'),('cross','b',0,5,'-')])

    def test_order_not_just_two_genes(self):
        self.assertEqual(pr.arm_order({'FGFR3':[(90,199,'-')],'TACC3':[(0,70,'-')]}),'ordered_minus')
        self.assertEqual(pr.arm_order({'FGFR3':[(20,70,'+')],'TACC3':[(2,10,'+')]}),'two_parents_not_ordered')
        self.assertEqual(pr.arm_order({'FGFR3':[(2,70,'+')]}),'one_parent_only')
        self.assertEqual(pr.gene_strand('-','-'),'+');self.assertEqual(pr.gene_strand('+','-'),'-')
        self.assertEqual(pr.getseq(io.BytesIO(b'>x\nAACC\nTTGG\nAAAA\n'),{'x':(12,3,4,5)},'x',3,9),'CTTGGA')

    @unittest.skipUnless(os.environ.get('SYNG_SMOKE_ROOT') and shutil.which('impg') and shutil.which('samtools'), 'set SYNG_SMOKE_ROOT on MooseFS for CLI smoke')
    def test_real_cli(self):
        rand=random.Random(66); seq=''.join(rand.choices('ACGT',k=3000));cs,ce,ts,te=400,800,1900,2250
        fused=seq[cs:ce]+'TGAGCTAGA'+seq[ts:te]; probe=fused[ce-cs-50:ce-cs+59]
        with tempfile.TemporaryDirectory(dir=os.environ['SYNG_SMOKE_ROOT']) as td:
            r=Path(td);base=r/'indexes/syng/chm13-grch38-flnc-v1';g=base/'graph';inp=base/'inputs';out=r/'results/syng-flnc-v1';an=out/'annotation';j=out/'junction';tmp=r/'scratch/isoseq-syng';
            for p in (g,inp,an,j,tmp):p.mkdir(exist_ok=True,parents=True)
            refs=f'>{pr.SRC}\n{seq}\n>{pr.G38}\n{seq}\n';reads={pr.READ+'mock1':fused,pr.READ+'mock2':fused.translate(pr.RC)[::-1],pr.READ+'parent':seq[200:900]}
            (inp/'references.fa').write_text(refs);fa=inp/'paths.fa';fa.write_text(refs+''.join(f'>{k}\n{v}\n' for k,v in reads.items()))
            subprocess.run(['samtools','faidx',str(fa)],check=True);subprocess.run(['samtools','faidx','--fai-idx',str(an/'references.fa.fai'),str(inp/'references.fa')],check=True)
            subprocess.run([os.environ.get('IMPG','impg'),'syng','-t','2','-v','0','-f',str(fa),'-o',str(g/'pan')],check=True,cwd=tmp)
            (g/'validation.json').write_text('{"paths_checked_in_input_order":5}');(inp/'path-counts.json').write_text('{"ref_contigs":2,"flnc_paths":3}')
            (an/'annotation.json').write_text('{"distinct_query_exons":2}');(an/'fusion-exons.bed').write_text(f'{pr.SRC}\t{cs}\t{ce}\tFGFR3.mock\t0\t+\n{pr.SRC}\t{ts}\t{te}\tTACC3.mock\t0\t+\n')
            (j/'junction.json').write_text('{"flnc_scanned":3}');(j/'junction-probes.fa').write_text('>join\n'+probe+'\n');(j/'exact-probe-reads.tsv').write_text('probe\tgraph_path\tstrand\njoin\t'+pr.READ+'mock1\t+\njoin\t'+pr.READ+'mock2\t-\n')
            try:pr.run(r)
            except Exception:
                for f in out.glob('.projection-*/step*.stderr'):print(f.name,f.read_text()[-1500:],file=sys.stderr)
                raise
            proj=out/'projection'; summary=json.loads((proj/'projection.json').read_text());self.assertEqual(summary['probes']['join']['both'],2);self.assertEqual(summary['probes']['join']['references'],[])
            with (proj/'read-evidence.tsv').open() as fd:rows={x['pacbio_qname']:x for x in csv.DictReader(fd,delimiter='\t')}
            self.assertEqual(rows['mock1']['exon_evidence'],'ordered_plus');self.assertEqual(rows['parent']['exon_evidence'],'one_parent_only')
            # Closed-syncmer choice can differ on an independently stored RC path. If exon
            # projection drops it, the crossing tile and the exact-read evidence must retain it.
            self.assertIn(rows['mock2']['exon_evidence'],('ordered_minus','one_parent_only','no_projected_exon'))
            self.assertEqual(rows['mock2']['syncmer_probes_and_strands'],'join:-');self.assertEqual(rows['mock2']['exact_whole_probes'],'join')
            with gzip.open(proj/'projected-exons.gff3.gz','rt') as fd:self.assertIn(pr.G38,{unquote(l.split('\t')[0]) for l in fd if not l.startswith('#')})

if __name__=='__main__':unittest.main()
