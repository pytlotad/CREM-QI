# Audit 919 (print only): job list (no trailing spaces).  Program local919.cpp.  918 P lines (PSTART 1, H 0,005, TEND 6e4, EEV 1) + PHD=1:
# state (1, 1/2) k 1 at q 10 / 30 / 100, state (2, 1/2) k 4 at q 10; 5 channels (20 runs).  Names as in 918 (control against runs918.tar.xz).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
J = [x for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-918', 'runs', 'jobs918.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.startswith('P_')]
keep = lambda nm: any(nm.endswith(s) for s in ('_n1_L1_q10_k10', '_n1_L1_q30_k10', '_n1_L1_q100_k10', '_n2_L1_q10_k40'))
print('\n'.join(' '.join(x.split()) + ' PHD=1' for x in J if keep(x.split()[0])))
