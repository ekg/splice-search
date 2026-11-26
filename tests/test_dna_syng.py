import io, sys, tempfile, unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'scripts/dna_syng')]
import streams, refine, check_candidates as audit, geometry

class TestDnaBreakends(unittest.TestCase):
    def test_source_roles_and_invalid_quality(self):
        self.assertEqual(streams.fastq_record(io.BytesIO(b'@X/1 1:N:0:A\nACGT\n+\nIIII\n'),1)[0],b'X')
        for row in (b'@X/2\nACGT\n+\nIIII\n',b'@X 2:N:0:A\nACGT\n+\nIIII\n',b'@X 1:N:0:A\nACGT\n+\nII\n'):
            with self.assertRaises(AssertionError):streams.fastq_record(io.BytesIO(row),1)
    def test_bam_native_chromosome_binding(self):
        for label in ('4','chr4'):
            self.assertEqual(streams.native_contig('chr4',1000,{label:1000}),label)
        for hdr in ({}, {'4':950}, {'4':1000,'chr4':1000}, {'alt4':1000}):
            with self.assertRaises(streams.ContigBindingError):streams.native_contig('chr4',1000,hdr)
        with self.assertRaises(streams.ContigBindingError):streams.native_contig('chrM',1000,{'MT':1000})
    def test_coupled_breakend_orientation(self):
        a=('chr1',490,'L');b=('chr2',232,'R');self.assertEqual(refine.normalized(a,b,'AAC'),refine.normalized(b,a,'GTT'));self.assertNotEqual(refine.normalized(a,b,'AAC'),refine.normalized(a,b,'GTT'))
    def test_transcript_span_gap_and_strand(self):
        def row(a,b,n,s):
            v=['.']*16;v[2:6]=['chr1',s,str(a),str(b)];v[12]=n;return '\t'.join(v)+'\n'
        at=audit.transcript_labels([row(0,10,'reused','+'),row(20,30,'reused','+'),row(8,14,'five','+'),row(34,45,'three','-')]);self.assertFalse(at(('GRCh38#0#chr1',18,'L')))
        x=audit.annotated({'end1':('GRCh38#0#chr1',14,'L'),'end2':('GRCh38#0#chr1',40,'L')},at);self.assertEqual(x['orientation_compatible_5prime_3prime_gene_pairs'],[('five','three')]);self.assertFalse(at(('GRCh38#0#chr1',14,'R')))
    def test_two_observed_mates_not_just_discordant_coordinates(self):
        e=[('1',1000,'L'),('2',2400,'R')];a=('1',830,980,False,'2',2420,True);b=('2',2420,2570,True,'1',830,False)
        self.assertTrue(geometry.actual_pair(e,0,{1:[a],2:[b]}));self.assertTrue(geometry.actual_pair(e[::-1],0,{1:[a],2:[b]}))
        self.assertFalse(geometry.actual_pair(e,0,{1:[a]}));self.assertFalse(geometry.actual_pair(e,0,{1:[a,a],2:[b]}));self.assertFalse(geometry.actual_pair(e,0,{1:[a],2:[b[:5]+(831,False)]}));self.assertFalse(geometry.actual_pair([('1',1000,'R'),e[1]],0,{1:[a],2:[b]}))
    def test_literal_carries_block_not_path_and_counts_overlaps(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/'x.fa';p.write_bytes(b'>GRCh38#0#chr1\nACGTAC\nAAAAAA\n>CHM13#0#chr1\nGGGGTC\n');o=p.read_bytes();Path(str(p)+'.fai').write_text(f'GRCh38#0#chr1\t12\t{o.index(b"ACGTAC")}\t6\t7\nCHM13#0#chr1\t6\t{o.index(b"GGGGTC")}\t6\t7\n');f=refine.Fasta(p)
            try:
                c=audit.literal_counts(f,{'TACA','AAAA','AAGG','GACC'},block=3);self.assertEqual(dict(c['TACA']),{'GRCh38#0':1});self.assertEqual(c['AAAA']['GRCh38#0'],3);self.assertFalse(c['AAGG']);self.assertEqual(c['GACC']['CHM13#0'],1)
            finally:f.f.close()

if __name__=='__main__':unittest.main()
