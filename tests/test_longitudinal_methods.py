"""Synthetic assay/assembly regressions. Use TMPDIR under project scratch when running locally."""
from pathlib import Path
import shutil, subprocess, sys, tempfile, unittest
ROOT=Path(__file__).resolve().parents[1]; SRC=ROOT/'scripts/longitudinal';sys.path.insert(0,str(SRC))
import test_fragment_cli, test_sv_cli, local_dna_model

class LongitudinalMethods(unittest.TestCase):
    @unittest.skipUnless(shutil.which('g++'),'needs g++ and zlib')
    def test_pair_counter(self):
        with tempfile.TemporaryDirectory() as work:
            exe=Path(work)/'scanner';subprocess.run(['g++','-O2','-std=c++17',SRC/'fragment_scan.cpp','-lz','-o',exe],check=True);subprocess.run([exe,'--self-test'],check=True);test_fragment_cli.check(exe)
    @unittest.skipUnless(shutil.which('samtools'),'needs samtools')
    def test_joint_indexed_bams(self):
        test_sv_cli.run(SRC/'paired_sv.py')
    def test_assembled_equivalent_cuts(self):
        local_dna_model.fixture()
