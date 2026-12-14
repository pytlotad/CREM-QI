# Audit 1073: job list (no trailing spaces).  Program ../section-1065/local1065.cpp (SPHI unset).  1059 Z lines with E0=0.8660254038 (L 3/2),
# TEND=360000, names n3_L5 -> n3_L3.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
L59 = [x for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1059', 'runs', 'jobs1059.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
out = []
for x in L59:
    if not x.startswith('Z_'): continue
    assert ' E0=0.5527707984 ' in x and ' TEND=120000 ' in x and '_n3_L5_' in x and 'SPHI' not in x
    out.append(x.replace('_n3_L5_', '_n3_L3_').replace(' E0=0.5527707984 ', ' E0=0.8660254038 ').replace(' TEND=120000 ', ' TEND=360000 '))
print('\n'.join(out))
