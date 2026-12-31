# Audit 1419: 12 runs of local1419 (+ 4 of local1325 for K1) = R lines (1S, empty field) of ../section-1325/runs/jobs1325.py B with the return
# off (LL=0 SRET=0 SAVG=0; XRET 1 kept), as 1403.  P: RR 2 RRP 1 TEND 3e5; K: RR 1 RRP 1 TEND 1000; Q: RR 1 RRP 0 TEND 1000 (old detector);
# Qref: the Q line run by local1325 (binary chosen by the prefix BIN=).
import sys, subprocess, os
src = subprocess.run([sys.executable, '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'section-1325', 'runs', 'jobs1325.py'),
                      'B', 'X'], capture_output=True, text=True, check=True).stdout
J = []
for l in src.splitlines():
    name, line = l.split(' ', 1)
    if not name.startswith('R_'): continue
    ch = name[2:]
    for a, b in ((' LL=1 ', ' LL=0 '), (' SRET=1 ', ' SRET=0 '), (' SAVG=1 ', ' SAVG=0 '), (' RR=0 ', ' RR=@ ')):
        assert line.count(a) == 1, (a, ch); line = line.replace(a, b)
    assert line.endswith(' TEND=300000')
    short = line[:-len('300000')] + '1000'
    J.append(f'P_{ch} local1419 ' + line.replace(' RR=@ ', ' RR=2 ') + ' RRP=1')
    J.append(f'K_{ch} local1419 ' + short.replace(' RR=@ ', ' RR=1 ') + ' RRP=1')
    J.append(f'Q_{ch} local1419 ' + short.replace(' RR=@ ', ' RR=1 ') + ' RRP=0')
    J.append(f'Qref_{ch} local1325c ' + short.replace(' RR=@ ', ' RR=1 '))
assert len(J) == 16
J.sort(key=lambda s: (not s.startswith('P_Ps'), not s.startswith('P_')))   # longest first
for l in J: print(l)
