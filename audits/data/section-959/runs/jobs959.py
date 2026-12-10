# Audit 959: job list.  Program ../section-952/local952.cpp unchanged.  Lines = 953 X lines + quasi-3D switches (904).
# A: D3 1 SOF 0 TILT 0, e 0.3, n 1 / 2, five channels.  B: D3 1 SOF 1 TILT 60, e 0.5, n 1 / 2, spin channels.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
P = {x.split()[0]: x.strip() for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-953', 'runs', 'jobs953.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()}
CH = ('P_Q_H_Z', 'P_F_H_F0', 'P_F_H_F1', 'P_P_P_pPs', 'P_P_P_oPs'); L = []
for arm, e, chs, sw in (('B', '050', CH[1:], 'D3=1 SOF=1 TILT=60'), ('A', '030', CH, 'D3=1 SOF=0 TILT=0')):
    for n in (2, 1):
        for c in chs:
            nm = f"X_{c}_n{n}_L1_q100_k{'10' if n == 1 else '40'}_e{e}"; t = P[nm].split(); t[0] = arm + nm[1:]; L.append(' '.join(t) + ' ' + sw)
print('\n'.join(L))
