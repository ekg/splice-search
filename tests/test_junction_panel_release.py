"""Synthetic release tests. No sample evidence or real assembly index required."""
import csv
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/dna_census'))
import run_junction_panel as lane
from accept_panel_context import tally


class PanelContextRelease(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.base=Path(self.tmp.name);self.four=self.base/'four';self.full=self.base/'full'
        self.four.mkdir();self.full.mkdir();self.ctrl='Dfce94d15576e40af1d33dc';self.rows={self.ctrl:{'tier':lane.SUPPORTED[0]},'synthetic':{'tier':'local_PBMC_support'}}
        for file in ('launch.json','four-set-parity.json'):(self.base/file).write_text('{}')
        (self.full/'config.json').write_text(json.dumps({'paths_expected':10,'bases_expected':10000,'sets':['REF','Fifth'],'sha256':{}}));(self.full/'complete.json').write_text('{}')
    def emit(self,full=False,mismatch=False):
        out=[]
        for i,key in enumerate(self.rows):
            counts={}
            for role in ('flank1_40','flank2_40','join22','join33','joined40','joined96'):
                v={'GRCh38#0':1} if 'flank' in role or i else {}
                if full and ((not i and role=='join22') or (i and 'flank' in role)):v['Fifth#1']=1
                if mismatch and v.get('GRCh38#0'):v['CHM13#0']=v.pop('GRCh38#0')
                counts[role]={'occurrences':sum(v.values()),'sets_with_hit':len(v),'by_set':v,'reason':None}
            out.append({'id':key,'placement':'verified_same_path_join' if i else 'no_verified_join','literal':counts,'unique_anchor_sets':['GRCh38#0'] if i else [],'ambiguous_only_sets':[]})
        ((self.full if full else self.four)/'summary.jsonl').write_text(''.join(json.dumps(z)+'\n' for z in out))
    def test_literal_only_is_not_a_new_placement_or_new_DNA_call(self):
        self.emit();self.emit(full=True)
        with patch.object(lane,'OUT',self.base):s=lane.release(self.rows,self.four,self.full)
        self.assertEqual(s['by_original_stratum'][lane.SUPPORTED[0]]['short_word_newly_found'],1)
        self.assertEqual(s['FGFR3_TACC3_control']['placement'],'no_verified_join')
        table=(self.base/'panel-context.tsv').read_text();self.assertNotIn('local_PBMC',table)
        rows=list(csv.DictReader(io.StringIO(table),delimiter='\t'));self.assertEqual([r['original_DNA_stratum'] for r in rows],[lane.SUPPORTED[0],'other_audited'])
    def test_final_check_keeps_short_only_separate_from_unique_placement(self):
        keys=[self.ctrl]+[f'synthetic{i}' for i in range(1422)]
        supported=[dict(id=e,tier=lane.SUPPORTED[0 if i<672 else 1]) for i,e in enumerate(keys[:741])]
        table=[]
        for i,key in enumerate(keys):
            t=supported[i]['tier'] if i<741 else 'other_audited'
            table.append(dict(id=key,original_DNA_stratum=t,four_short_word=0,four_long_word=0,full_short_word=int(i==0),full_long_word=0,full_join40_placements=0,full_join96_placements=0,full_unique_anchor_sets=0,full_only_ambiguous_sets=0,full_sets_short_word=int(i==0),full_sets_long_word=0,four_placement_status='no_verified_join',full_placement_status='no_verified_join'))
        _,_,status,control=tally(table,supported);self.assertEqual(status,{'models':741,'short_or_long_word_only':1,'no_checked_junction_word':740});self.assertEqual(control['placement'],'no_verified_join')
        table[0]['full_unique_anchor_sets']=1
        with self.assertRaises(AssertionError):tally(table,supported)

    def test_matching_totals_do_not_rescue_misbound_assembly_axes(self):
        self.emit();self.emit(full=True,mismatch=True)
        with patch.object(lane,'OUT',self.base),self.assertRaises(AssertionError):lane.release(self.rows,self.four,self.full)
        self.assertFalse((self.base/'panel-context.json').exists())
