#!/usr/bin/env python3
"""After the two independent full observation stages and their accepted collector, freeze RNA calls,
then quantify raw long/short RNA. No timeout, loop, speculative retry, read upload or DNA recruitment."""
import argparse
import fcntl
import os
from pathlib import Path
import select
import shutil
import subprocess
import sys
from heldout_inputs import H,O,put,j,sha

HERE=Path(__file__).resolve().parent

def main(pid,tick):
    assert __debug__ and os.environ['TMPDIR']==str(H) and len(os.sched_getaffinity(0))<=12;os.umask(0o077);lk=(H/'full-postprocess.lock').open('a');fcntl.flock(lk,fcntl.LOCK_EX|fcntl.LOCK_NB);cfg={k:sha(HERE/k) for k in ('collect_rna.py','freeze_rna.py','recount_rna.py','short_recount.py','continue_full.py')};b=j(O/'b01-RNA-recount.json');assert b['control_replay_agrees_with_original'] and b['all_discovery_molecule_short_words_reproduced'] and b['frozen_RNA_sha256']==sha(O/'b01-RNA-freeze.json');assert j(O/'b01-RNA-freeze-configuration.json')['code_sha256']==cfg['freeze_rna.py'] and j(O/'b01-collection-configuration.json')['code_sha256']==cfg['collect_rna.py'] and j(O/'score-walk-fixture-v2.json')['config']['python']==cfg['recount_rna.py'] and j(O/'short-RNA-preflight.json')['runner_sha256']==cfg['short_recount.py'];bindings={k:sha(O/(k+'.json')) for k in ('b01-collected','b01-RNA-freeze','b01-RNA-recount','short-RNA-preflight','annotated-rna-competitors')};put(O/'full-RNA-continuation.json',{'code':cfg,'qualification':bindings,'source_job_pid':pid,'source_job_start_ticks':tick,'deadline':None,'effective_affinity':sorted(os.sched_getaffinity(0)),'sequence':['wait for full-collected receipt','freeze reference/competitive model and sequence-group definitions','post-freeze long-read recount and whole-library control comparison','unfiltered short RNA: matched sample calibration then other intake-accepted libraries'],'scope':'no WGS, no assumed number of biological events, no filtered graph or cross-library pooling'},0o644);ready=O/'full-collected.json'
    if not ready.is_file():
        try:fd=os.pidfd_open(pid)
        except ProcessLookupError:assert ready.is_file(),'collector exited without a seal'
        else:
            if not ready.is_file():
                assert int(Path(f'/proc/{pid}/stat').read_text().rsplit(')',1)[1].split()[19])==tick,'upstream PID reused';print('ARMED ON FULL BLIND COLLECTION',flush=True);select.select([fd],[],[])
            os.close(fd)
    assert ready.is_file() and j(ready)['all_heldout_rescue_rows_reproduced'] and j(ready)['counts']['inputs']==15112246
    for script,args,receipt in [('freeze_rna.py',['full'],'full-RNA-freeze'),('recount_rna.py',['full'],'full-RNA-recount'),('short_recount.py',[],'short-unfiltered-summary')]:
        assert all(sha(HERE/k)==v for k,v in cfg.items()) and all(sha(O/(k+'.json'))==v for k,v in bindings.items());assert shutil.disk_usage(H).free>=300*(1<<30),'low shared storage; hold';assert int(next(l for l in Path('/proc/meminfo').read_text().splitlines() if l.startswith('MemAvailable:')).split()[1])>64*(1<<20),'low shared RAM; hold'
        subprocess.run([sys.executable,'-B','-u',HERE/script,*args],check=True);assert (O/(receipt+'.json')).is_file();print('FULL STAGE CLOSED',receipt,flush=True)
    put(O/'full-RNA-surveys-closed.json',{'launch':sha(O/'full-RNA-continuation.json'),'receipts':{k:sha(O/(k+'.json')) for k in ('full-collected','full-RNA-freeze','full-RNA-recount','short-unfiltered-summary')},'limits':'Final acceptance, event interpretation, post-RNA DNA comparison and release remain separate.'},0o644)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('collector_pid',type=int);p.add_argument('collector_start_ticks',type=int);a=p.parse_args();main(a.collector_pid,a.collector_start_ticks)
