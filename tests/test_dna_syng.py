import io, sys, tempfile, unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'scripts/dna_syng')]
import streams, refine, check_candidates as audit

class TestDnaBreakends(unittest.TestCase):
    def test_source_roles_and_invalid_quality(self):
        self.assertEqual(streams.fastq_record(io.BytesIO(b'@X/1 1:N:0:A\nACGT\n+\nIIII\n'),1)[0],b'X')
        for row in (b'@X/2\nACGT\n+\nIIII\n',b'@X 2:N:0:A\nACGT\n+\nIIII\n',b'@X 1:N:0:A\nACGT\n+\nII\n'):
            with self.assertRaises(AssertionError):streams.fastq_record(io.BytesIO(row),1)
    def test_coupled_breakend_orientation(self):
        a=('chr1',490,'L');b=('chr2',232,'R');self.assertEqual(refine.normalized(a,b,'AAC'),refine.normalized(b,a,'GTT'));self.assertNotEqual(refine.normalized(a,b,'AAC'),refine.normalized(a,b,'GTT'))
    def test_literal_carries_block_not_path_and_counts_overlaps(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/'x.fa';p.write_bytes(b'>GRCh38#0#chr1\nACGTAC\nAAAAAA\n>CHM13#0#chr1\nGGGGTC\n');o=p.read_bytes();Path(str(p)+'.fai').write_text(f'GRCh38#0#chr1\t12\t{o.index(b"ACGTAC")}\t6\t7\nCHM13#0#chr1\t6\t{o.index(b"GGGGTC")}\t6\t7\n');f=refine.Fasta(p)
            try:
                c=audit.literal_counts(f,{'TACA','AAAA','AAGG','GACC'},block=3);self.assertEqual(dict(c['TACA']),{'GRCh38#0':1});self.assertEqual(c['AAAA']['GRCh38#0'],3);self.assertFalse(c['AAGG']);self.assertEqual(c['GACC']['CHM13#0'],1)
            finally:f.f.close()

if __name__=='__main__':unittest.main()
