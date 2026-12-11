# Audit 983: job list (argv[1] output dir with the 981 dumps A_S_<ch>.0/.1).  Program ../section-982/local982.cpp unchanged.  981 phase-2 lines (RADANG 1,
# RADW 1, RADWC = W, RADSUB 2; 2p and 2s in 4 channels) + RADSYM 2 (seed -> P_0, upper copy -> P_l: 2p P_1, 2s P_0).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); O = sys.argv[1]
J = [x.strip() for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-981', 'runs', 'jobs981.py'), '2', O], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
print('\n'.join('S' + x[1:] + ' RADSYM=2' for x in J))
