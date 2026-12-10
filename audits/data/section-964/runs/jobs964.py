# Audit 964: job list.  Program local964.cpp (= local962 + SOQ + SSD; prereg name DIP -> SSD, DIP was taken).  q 10.
# P: o-Ps (+1/2, +1/2) (2, 3/2) k 0.5 / 1 / 2 (956 PA-type lines) + DARW 1 DSEL 1 HFC 1 ANN 1 SPS 1 SOQ 1 SSD 1;  Q: same with SSD 0;
# K: 962 N o-Ps 2S k 2 + SOQ 1 SSD 1 (bytewise as 962 except "# 964").
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
def jl(p): return {x.split()[0]: ' '.join(x.split()) for x in subprocess.run([sys.executable, p], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()}
P923 = jl(os.path.join(A, 'section-923', 'runs', 'jobs923.py')); P962 = jl(os.path.join(A, 'section-962', 'runs', 'jobs962.py'))
def l32(nm):
    t = P923[nm].split(); t[0] = t[0].replace('_n1_L1_', '_n2_L3_')
    return ' '.join('N0=2.00' if a.startswith('N0=') else 'E0=0.6614378278' if a.startswith('E0=') else a for a in t)
BASE = ' DARW=1 DSEL=1 HFC=1 ANN=1 SPS=1 SOQ=1'
L = [f"P_{l32(f'P_P_P_oPs_n1_L1_q10_{kt}')}{BASE} SSD=1" for kt in ('k05', 'k10', 'k20')]
L += [f"Q_{l32(f'P_P_P_oPs_n1_L1_q10_{kt}')}{BASE}" for kt in ('k05', 'k10', 'k20')]
L += ['K' + P962['N_P_P_P_oPs_n2_L1_q10_k20'][1:] + ' SOQ=1 SSD=1']
print('\n'.join(L))
