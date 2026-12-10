# Audit 960: job list.  Program ../section-952/local952.cpp unchanged.  959 B lines (953 X n 1 e 0.5 + D3 1), F=0 and o-Ps:  T: SOF 0 TILT 60; S: SOF 1 TILT 0.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
P = {x.split()[0]: x.strip() for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-953', 'runs', 'jobs953.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()}
L = []
for arm, sw in (('T', 'D3=1 SOF=0 TILT=60'), ('S', 'D3=1 SOF=1 TILT=0')):
    for c in ('P_F_H_F0', 'P_P_P_oPs'):
        nm = f"X_{c}_n1_L1_q100_k10_e050"; t = P[nm].split(); t[0] = arm + nm[1:]; L.append(' '.join(t) + ' ' + sw)
print('\n'.join(L))
