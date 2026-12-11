# Audit 984: job list (argv[1] phase, argv[2] output dir).  Program local984.cpp.  981 lines (RADANG 1, RADW 1, RADWC = W, RADSUB 2) + RADRAD 1;
# phase 1: 1s (4 channels, TEND 8000, RADOUTS 4000, 8000); phase 2: 2p and 2s (4 channels) + RADSYM 2 (as 983), seeds R_S_<ch>.0/.1 from phase 1.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); ph, O = sys.argv[1], sys.argv[2]
J = [x.strip() for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-981', 'runs', 'jobs981.py'), ph, O], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
L = [x.replace('A_', 'R_') + ' RADRAD=1' + ('' if ph == '1' else ' RADSYM=2') for x in J]
print('\n'.join(L))
