#!/usr/bin/env python3
"""Emit public, typed continuation arguments from *saved, pinned* intake artifacts. No model output parsing."""
import hashlib
import json
from pathlib import Path

A = Path('/moosefs/erikg/fgfr3-tacc3/results/longitudinal-v1/A')
PINS = {
    'intake-verdict.json': '2e02abdfc78a0d9dc57ff719e5343d49d155d705e2907cff1f1983c622f51b75',
    'intake.json': 'b588328de43949ccae68db87e0d875405169459eff24cec692333b5f4fd898b8',
    'N-identity.json': 'f95b6c81fd3c314c9b07230baeb2b22530285456ef3473508eaf258433e8edae',
    'T-identity.json': '6e7cb6aeaef2b93bb33c9869bbe2561433f941229ec97386052161435ed1732b',
}

def gate(raw):
    obj = json.loads(raw)
    if not isinstance(obj, dict) or set(obj) != {'rna', 'dna', 'reason'}:
        raise ValueError('unexpected intake verdict schema')
    if (obj['rna'] not in ('count', 'hold') or obj['dna'] not in ('run', 'hold') or
            not isinstance(obj['reason'], str) or not obj['reason'].strip()):
        raise ValueError('invalid intake verdict')
    return {k: obj[k] for k in ('rna', 'dna')}

def prepare(root=A):
    data = {}
    for key, digest in PINS.items():
        raw = (root / key).read_bytes()
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError('changed intake receipt: ' + key)
        data[key] = raw
    grant = gate(data['intake-verdict.json'])
    if grant['dna'] == 'run' and not all(json.loads(data[t+'-identity.json'])['gate'] ==
            'consistent_at_tested_sites' for t in ('T', 'N')):
        raise ValueError('missing paired DNA identity gate')
    return {'checkpoint': PINS['intake-verdict.json'], **grant}

if __name__ == '__main__':
    print(json.dumps(prepare(), sort_keys=True))
