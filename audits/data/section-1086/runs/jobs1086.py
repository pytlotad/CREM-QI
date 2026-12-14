# Audit 1086: job list.  14 lines of ../../section-1080/runs/jobs1080.py (same names) + CMD=1; program ../../section-1085/local1085.cpp.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
x = [l.rstrip() for l in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-1080', 'runs', 'jobs1080.py')], capture_output=True, text=True, check=True).stdout.split('\n') if l.strip()]
assert len(x) == 14; print('\n'.join(l + ' CMD=1' for l in x))
