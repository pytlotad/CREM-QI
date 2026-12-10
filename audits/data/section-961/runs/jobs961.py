# Audit 961: job list.  Program local961.cpp (= local952 + SOF 2).  K: 959 B F=0 n 2 (SOF 1).  P: 904 S lines (MODE 0, one spin) TILT 60, SOF 2.
# L: 959 B lines (953 X e 0.5 + D3 1 TILT 60) with SOF 2; n 1 CAPMIN 80000.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
def lines(p): return {x.split()[0]: x.strip() for x in subprocess.run([sys.executable, p], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()}
B = lines(os.path.join(A, 'section-959', 'runs', 'jobs959.py')); S = lines(os.path.join(A, 'section-904', 'runs', 'jobs904.py'))
L = ['K' + B['B_P_F_H_F0_n2_L1_q100_k40_e050'][1:]]
for n in (1, 2):
    for c in ('P_F_H_F0', 'P_F_H_F1', 'P_P_P_pPs', 'P_P_P_oPs'):
        nm = f"B_{c}_n{n}_L1_q100_k{'10' if n == 1 else '40'}_e050"; t = B[nm].replace('SOF=1', 'SOF=2')
        if n == 1: t = t.replace('CAPMIN=20000', 'CAPMIN=80000')
        L.append('L' + t[1:])
for sp in ('H', 'P'):
    for n in (1, 2): L.append('P' + S[f"S_{sp}_S1_n{n}_t60"][1:].replace('SOF=1', 'SOF=2'))
print('\n'.join(L))
