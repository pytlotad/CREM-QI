# Audit 1404: 8 runs of local1404 (= local1325 + LLACC).  1S: R lines (empty field, 3e5 a.u.) and 2P: A lines (2e5 a.u., without DUMPF) of
# ../section-1325/runs/jobs1325.py, with the return off (SRET=0 SAVG=0), LL 1 kept, and the field account on: GBAL=1 LLACC=1 (TDRAG 0, EDEB 0).
import sys, subprocess, os, re
def src(st):
    return subprocess.run([sys.executable, '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'section-1325', 'runs', 'jobs1325.py'),
                           st, 'X'], capture_output=True, text=True, check=True).stdout
J = []
for st, pref in (('B', 'R_'), ('A', 'A_')):
    for l in src(st).splitlines():
        name, line = l.split(' ', 1)
        if not name.startswith(pref): continue
        ch = name[2:]
        for a, b in ((' SRET=1 ', ' SRET=0 '), (' SAVG=1 ', ' SAVG=0 '), (' GBAL=0 ', ' GBAL=1 LLACC=1 ')):
            assert line.count(a) == 1, (a, ch); line = line.replace(a, b)
        assert ' LL=1 ' in line
        line = re.sub(r' DUMPF=\S+', '', line)
        J.append(('S1_' if st == 'B' else 'P2_') + ch + ' ' + line)
assert len(J) == 8
for l in J: print(l)
