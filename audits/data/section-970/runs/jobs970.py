# Audit 970: job list (argv[1] phase 1 / 2, argv[2] output dir).  Program local970.cpp.  Phase 1: 968 1s dump lines + RADORB 1.
# Phase 2: 968 P / L lines + RADORB 1 RADPM 1, 8 angles x 0.003 / 0.01 / 0.03, RDW 3000, TEND 33000.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); ph, O = sys.argv[1], sys.argv[2]
J = [x.strip() for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-968', 'runs', 'jobs968.py'), ph, O], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
if ph == '1': L = [x + ' RADORB=1' for x in J]
else: L = [x.replace('RDW=2000', 'RDW=3000').replace('TEND=32000', 'TEND=33000') + ' RADORB=1 RADPM=1 RADROTS=0,45,90,135,180,225,270,315 RADS0S=0.003,0.01,0.03' for x in J if x[:2] in ('P_', 'L_')]
print('\n'.join(L))
