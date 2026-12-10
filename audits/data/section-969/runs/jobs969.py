# Audit 969: job list.  Program local969.cpp.  968 phase-2 lines P (2p, four channels) and L (2s, hydrogen F0) + RADROTS (8 angles) + RADS0S (3 sizes);
# RADIN = 968 1s dumps extracted to the output dir O (argv[1]).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); O = sys.argv[1]
J = [x.strip() for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-968', 'runs', 'jobs968.py'), '2', O], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
L = [x + ' RADROTS=0,45,90,135,180,225,270,315 RADS0S=0.03,0.1,0.3' for x in J if x[:2] in ('P_', 'L_')]
print('\n'.join(L))
