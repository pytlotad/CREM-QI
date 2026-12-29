# Audit 1403: 8 runs of local1325 (unchanged) = R lines (1S, empty field) of ../section-1325/runs/jobs1325.py B, with the return switched off
# (LL=0 SRET=0 SAVG=0; XRET 1 kept) and radiation reaction RR on: P = RR 2 (dipole of the field density |psi|^2, 877), K = RR 1 (dipole of the
# particles, control).  P: TEND 300000 (as R), K: TEND 60000.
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
    J.append(f'P_{ch} ' + line.replace(' RR=@ ', ' RR=2 '))
    J.append(f'K_{ch} ' + line.replace(' RR=@ ', ' RR=1 ')[:-len('300000')] + '60000')
assert len(J) == 8
for l in J: print(l)
