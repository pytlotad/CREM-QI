# Audit 1087: job list.  12 lines of ../../section-1069/runs/jobs1069.py (same names) + EAVG=1 CMD=1; program ../../section-1085/local1085.cpp.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
x = [l.rstrip() for l in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1069', 'runs', 'jobs1069.py')], capture_output=True, text=True, check=True).stdout.split('\n') if l.strip()]
assert len(x) == 12; print('\n'.join(l + ' EAVG=1 CMD=1' for l in x))
