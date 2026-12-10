# Audit 968: job list in two phases (argv[1] = 1: 1s dumps; 2: seeded runs).  Program local968.cpp (= local965 + RAD).  O = output dir (argv[2]).
# S: 923 (1, 1/2) q 10 k 1, TEND 2e4, RAD 1 RADOUT.  P: l32 (2, 3/2) of the same line, RADIN = 1s dump of the channel, TSEED 3e4, RADS0 0.3, RDDT 0.5,
# RDW 2000, TEND 3.2e4.  A: hydrogen F0 P with RADS0 1.0.  L: hydrogen F0 (2, 1/2) (923 q 10 k 4) with the 1s seed, RADS0 0.3.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); ph, O = sys.argv[1], sys.argv[2]
P923 = {x.split()[0]: ' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()}
CH = {'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1', 'pPs': 'P_P_P_pPs', 'oPs': 'P_P_P_oPs'}
def sub(t, kv):
    t = t.split()
    for k, v in kv.items(): t = [f"{k}={v}" if a.startswith(k + '=') else a for a in t]
    return ' '.join(t)
def l32(nm): t = P923[nm].replace('_n1_L1_', '_n2_L3_'); return sub(t, {'N0': '2.00', 'E0': '0.6614378278'})
SEED = 'RAD=1 TSEED=30000 RDDT=0.5 RDW=2000'
L = []
if ph == '1':
    for ch, pre in CH.items(): L.append('S_' + sub(P923[f'{pre}_n1_L1_q10_k10'], {'TEND': '20000'}) + f" RAD=1 RADOUT={O}/S_{ch}.rad")
else:
    for ch, pre in CH.items(): L.append('P_' + sub(l32(f'{pre}_n1_L1_q10_k10'), {'TEND': '32000'}) + f" {SEED} RADS0=0.3 RADIN={O}/S_{ch}.rad")
    L.append('A_' + sub(l32('P_F_H_F0_n1_L1_q10_k10'), {'TEND': '32000'}) + f" {SEED} RADS0=1.0 RADIN={O}/S_F0.rad")
    L.append('L_' + sub(P923['P_F_H_F0_n2_L1_q10_k40'], {'TEND': '32000'}) + f" {SEED} RADS0=0.3 RADIN={O}/S_F0.rad")
print('\n'.join(L))
