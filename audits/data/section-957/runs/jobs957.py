# Audit 957: job list (no trailing spaces).  Program local957.cpp (= local955 + SOQ).  (2, 3/2) lines as 956 (923 (1, 1/2) lines with N0=2.00 E0=0.6614378278).
# K: 947 B F0 q 10 k 1 without SOQ (bytewise as 947); S: 955 A F0 1S q 10 k 1 (HFC 1 SPS 1) + SOQ=1 (as 955 except "# 957" lines);
# H3 / H1: hydrogen F0 / F1 j 3/2 / j 1/2 q 10 k 0.5 / 1 / 2 + SOQ=1; P3 / P1: o-Ps (+1/2, +1/2) / (-1/2, -1/2) q 10 k 0.5 / 1 / 2 + SOQ=1.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
job = lambda sec: {x.split()[0]: ' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, sec, 'runs', f"jobs{sec[-3:]}.py")], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()}
P923, P955 = job('section-923'), job('section-955')
def l32(nm):
    t = P923[nm].split(); t[0] = t[0].replace('_n1_L1_', '_n2_L3_')
    return ' '.join('N0=2.00' if a.startswith('N0=') else 'E0=0.6614378278' if a.startswith('E0=') else a for a in t)
FLIP = {'F0': ('0.5', '-0.5'), 'F1': ('-0.5', '-0.5'), 'oPs': ('-0.5', '-0.5')}
def flip(line, ch):
    m1, m2 = FLIP[ch]; return ' '.join(f'MS1={m1}' if a.startswith('MS1=') else f'MS2={m2}' if a.startswith('MS2=') else a for a in line.split())
HP = {'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1', 'oPs': 'P_P_P_oPs'}; KT = ('k05', 'k10', 'k20')
L = ['K_' + l32('P_F_H_F0_n1_L1_q10_k10'), 'S_' + P955['A_P_F_H_F0_n1_L1_q10_k10'][2:] + ' SOQ=1']
for kt in KT:
    for ch in ('F0', 'F1'):
        b = l32(f'{HP[ch]}_n1_L1_q10_{kt}'); L += ['H3_' + b + ' SOQ=1', 'H1_' + flip(b, ch) + ' SOQ=1']
for kt in KT:
    b = l32(f'P_P_P_oPs_n1_L1_q10_{kt}'); L += ['P3_' + b + ' SOQ=1', 'P1_' + flip(b, 'oPs') + ' SOQ=1']
print('\n'.join(L))
