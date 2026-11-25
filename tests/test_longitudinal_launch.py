"""Exercise the continuation with fake Pi launches. No tools, patient data or model calls."""
import ast
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('prepare_cd', ROOT/'scripts/longitudinal/prepare_cd.py')
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)

class LongRunPolicy(unittest.TestCase):
    def test_only_saved_artifacts_may_release_lanes(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            verdict = b'{"rna":"count","dna":"hold","reason":"fixture"}\n'
            for key, raw in [('intake-verdict.json', verdict), ('intake.json', b'{}'),
                             ('N-identity.json', b'{"gate":"not_evaluable"}'), ('T-identity.json', b'{}')]:
                (p/key).write_bytes(raw)
            pins = {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in p.iterdir()}
            with patch.object(module, 'PINS', pins):
                self.assertEqual(module.prepare(p)['dna'], 'hold')
                envelope = verdict+b'\nOutput saved to: /test/gate.json (1 KB, 1 line). Read this file if needed.'
                with self.assertRaises(ValueError): module.gate(envelope)
                with self.assertRaises(ValueError): module.gate(verdict[:-4])
                (p/'intake-verdict.json').write_bytes(verdict.replace(b'hold', b'run'))
                with self.assertRaises(ValueError): module.prepare(p)

    def test_runtime_and_dependency_contract(self):
        js = r'''
const fs=require('fs'),assert=require('node:assert/strict');
const invoke=new (Object.getPrototypeOf(async()=>{}).constructor)('args','runs',fs.readFileSync('workflows/longitudinal_cd.js','utf8'));
(async()=>{
 const pin=process.argv[1];
 for(const rna of ['count','hold']) for(const dna of ['run','hold']){
  let keys=[]; const out=await invoke({checkpoint:pin,rna,dna},{all:async jobs=>{for(const j of jobs){
   assert.ok(Number.isSafeInteger(j.timeoutMs)&&j.timeoutMs>=604800000&&j.timeoutMs<=2147483647);
   assert.equal(j.model,'lunaroute/deepseek-4.1-flash');assert.equal(j.context,'fresh');keys.push(j.key);
  }return jobs.map(j=>({ok:true,runId:j.key,output:'anything\n\nOutput saved to: ...',outputReference:'fixture'}));}});
  assert.deepEqual(keys,[...(rna==='count'?['C-fragments']:[]),...(dna==='run'?['D-local-sv']:[])]);
  assert.equal(out.children.length,keys.length);
 }
 await assert.rejects(()=>invoke({checkpoint:'tampered',rna:'count',dna:'run'},{}));
})().catch(e=>{console.error(e);process.exitCode=1;});'''
        subprocess.run(['node', '-e', js, module.PINS['intake-verdict.json']], cwd=ROOT, check=True)
        profile = (ROOT/'.pi/agents/longitudinal-receipt-worker.md').read_text().splitlines()
        self.assertIn('timeoutMs: 604800000', profile)

    def test_no_short_subprocess_deadlines_in_analysis(self):
        for script in (ROOT/'scripts/longitudinal').glob('*.py'):
            for node in ast.walk(ast.parse(script.read_text())):
                if isinstance(node, ast.Call):
                    for kw in node.keywords:
                        if kw.arg == 'timeout' and isinstance(kw.value, ast.Constant) and kw.value.value is not None:
                            self.assertGreaterEqual(kw.value.value, 7*86400, f'{script.name}:{node.lineno}: seconds')
