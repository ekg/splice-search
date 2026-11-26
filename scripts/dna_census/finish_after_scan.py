#!/usr/bin/env python3
"""Managed, data-gated continuation. Block in the kernel on the exact producer PID, never an analysis timeout.
A dead PID is not a receipt. Missing/failed EOF seals stop downstream publication. Safe to start directly
on an already completed paired receipt using `ready` (e.g. after a Pi restart).
"""
import os, select, subprocess as sp, sys
from pathlib import Path
from preflight import H,J,O,put,st
D=Path(__file__).resolve().parent

def main():
    os.umask(0o077);assert __debug__ and st.gate() and 0<len(os.sched_getaffinity(0))<=8;cmd=sys.argv[1:];assert cmd==['ready'] or len(cmd)==2 and all(s.isdigit() for s in cmd);receipt=O/'scanned-pair.json';config=O/'scan-configuration.json';assert config.is_file();methods={p.name:st.sha(p) for p in [D/'finish_after_scan.py',D/'reconcile.py',D/'audit_all.py',D/'literal_panel.cpp',D/'test_audit.py']};put(O/'continuation-methods.json',{'methods':methods,'scan_config_sha256':st.sha(config),'gate':'two source-verified role seals then joint control before any all-candidate BAM audit; no elapsed-time trigger'},0o644)
    if not receipt.exists():
        if cmd==['ready']:raise SystemExit('HOLD: no accepted whole-pair receipt')
        pid,ticks=map(int,cmd)
        try:fd=os.pidfd_open(pid)
        except ProcessLookupError:
            if not receipt.exists():raise SystemExit('HOLD: producer gone without paired EOF receipt')
        else:
            try:
                if not receipt.exists():
                    stat=Path(f'/proc/{pid}/stat').read_text().rsplit(')',1)[1].split();assert int(stat[19])==ticks,'producer PID reused';args=Path(f'/proc/{pid}/cmdline').read_bytes().split(b'\0');assert any(a.endswith(b'dna_census/scan_all.py') for a in args),'wrong producer';poll=select.poll();poll.register(fd,select.POLLIN);print('GENOME CONTINUATION ARMED (kernel PID notification; no timer; no model waiting)',flush=True);poll.poll()
            finally:os.close(fd)
    if not receipt.is_file():raise SystemExit('HOLD: producer exited without paired EOF receipt; preserve checkpoints')
    pair=J(receipt);assert pair['configuration_sha256']==st.sha(config) and set(pair['roles'])==set('TN') and all(st.sha(H/f'scan-{r}/role.json')==v['private_role_sha256'] for r,v in pair['roles'].items());assert all(st.sha(D/name)==h for name,h in methods.items()),'method drift during wait';allowed=sorted(os.sched_getaffinity(0));env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',RAYON_NUM_THREADS='1');print('GENOME CONTINUATION START: verified T and N whole EOF receipts',flush=True);sp.run(['taskset','-c',','.join(map(str,allowed[:2])),sys.executable,'-u','-B',D/'reconcile.py','finish'],check=True,env=env);assert J(O/'joint-background.json')['positive_control_passed'],'HOLD: joint positive control gate';sp.run([sys.executable,'-u','-B',D/'test_audit.py'],env=env,check=True);sp.run([sys.executable,'-u','-B',D/'audit_all.py'],env=env,check=True);print('GENOME AUTOMATIC CONTINUATION SEALED: inspect actual aggregate results, do not infer protein/clinical calls',flush=True)
if __name__=='__main__':main()
