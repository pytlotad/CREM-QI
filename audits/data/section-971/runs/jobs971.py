# Audit 971: job list (argv[1] output dir with the 970 orbital 1s dumps).  Program local971.cpp.  970 phase-2 P lines (2p) with one seed size 0.03,
# no +/-, RDW 1000, + RR 6 GBAL 1 TDRAG 31000 PSUM 1 ADW 1000 DELTA 1e-3; D: FACC 3e4 TEND 8e4 (four channels); F: hydrogen F0 FACC 1e5 TEND 5e4.
import os, re, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); O = sys.argv[1]
J = [x.strip() for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-970', 'runs', 'jobs970.py'), '2', O], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip().startswith('P_')]
def fix(x, facc, tend):
    x = re.sub(r'RADS0S=\S+', 'RADS0S=0.03', x).replace(' RADPM=1', '').replace('RDW=3000', 'RDW=1000'); x = re.sub(r'TEND=\S+', f'TEND={tend}', x)
    return x + f' RR=6 GBAL=1 TDRAG=31000 PSUM=1 ADW=1000 DELTA=1e-3 FACC={facc}'
L = ['D' + fix(x, '3e4', 80000)[1:] for x in J]
L += ['F' + fix(x, '1e5', 50000)[1:] for x in J if x.startswith('P_P_F_H_F0')]
print('\n'.join(L))
