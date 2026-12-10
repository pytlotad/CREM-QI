# Audit 956: job list (no trailing spaces).  Program ../section-955/local955.cpp with default switches (= local947, DARW 0 = 947 arm B).
# (2, 3/2) lines = 923 (1, 1/2) lines of the same channel / q / k with N0=2.00 E0=0.6614378278 (as 947).  j 1/2 = same line with spins flipped.
# K: 947 B F0 q 10 k 1 (bytewise); J: hydrogen F0 / F1 j 1/2 q 10 k 0.5 / 1 / 2; Q3 / Q1: F0 / F1 j 3/2 / j 1/2 q 30 / 100 k 1;
# PA: o-Ps (+1/2, +1/2) k 0.5 / 2; PJ: o-Ps flipped k 0.5 / 1 / 2, p-Ps flipped k 1.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
P923 = {x.split()[0]: ' '.join(x.split()) for x in subprocess.run([sys.executable, os.path.join(A, 'section-923', 'runs', 'jobs923.py')], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()}
def l32(nm):
    t = P923[nm].split(); t[0] = t[0].replace('_n1_L1_', '_n2_L3_')
    return ' '.join('N0=2.00' if a.startswith('N0=') else 'E0=0.6614378278' if a.startswith('E0=') else a for a in t)
FLIP = {'F0': ('0.5', '-0.5'), 'F1': ('-0.5', '-0.5'), 'oPs': ('-0.5', '-0.5'), 'pPs': ('0.5', '-0.5')}
def flip(line, ch):
    m1, m2 = FLIP[ch]; return ' '.join(f'MS1={m1}' if a.startswith('MS1=') else f'MS2={m2}' if a.startswith('MS2=') else a for a in line.split())
HP = {'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1', 'oPs': 'P_P_P_oPs', 'pPs': 'P_P_P_pPs'}
L = ['K_' + l32('P_F_H_F0_n1_L1_q10_k10')]
L += ['J_' + flip(l32(f'{HP[ch]}_n1_L1_q10_{kt}'), ch) for kt in ('k05', 'k10', 'k20') for ch in ('F0', 'F1')]
for q in (30, 100):
    for ch in ('F0', 'F1'):
        b = l32(f'{HP[ch]}_n1_L1_q{q}_k10'); L += ['Q3_' + b, 'Q1_' + flip(b, ch)]
L += ['PA_' + l32(f'P_P_P_oPs_n1_L1_q10_{kt}') for kt in ('k05', 'k20')]
L += ['PJ_' + flip(l32(f'P_P_P_oPs_n1_L1_q10_{kt}'), 'oPs') for kt in ('k05', 'k10', 'k20')]
L += ['PJ_' + flip(l32('P_P_P_pPs_n1_L1_q10_k10'), 'pPs')]
print('\n'.join(L))
