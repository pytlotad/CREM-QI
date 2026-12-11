# Audit 985: job list (argv[1] output dir with the 978 dumps).  Program ../section-979/local979.cpp unchanged.  980 lines (4 channels) with DELTA 1e-2 (D2_) and 1e-1 (D1_).
import os, re, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); O = sys.argv[1]
J = [x.strip() for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-980', 'runs', 'jobs980.py'), O], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
L = []
for tag, dl in (('D2', '1e-2'), ('D1', '1e-1')):
    for x in J:
        assert ' DELTA=1e-3' in x; L.append(tag + x[1:].replace(' DELTA=1e-3', f' DELTA={dl}'))
print('\n'.join(L))
