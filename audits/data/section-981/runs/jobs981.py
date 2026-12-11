# Audit 981: job list (argv[1] phase, argv[2] output dir).  Program local981.cpp.  978 q100s2 lines (RADW 1, RADWC = W, RADSUB 2) + RADANG 1.
# Phase 1: 1s (4 channels), TEND 8000, RADOUTS 4000, 8000.  Phase 2: 2p (P) and 2s (L) per channel; L for F1 / pPs / oPs built from the P line of the
# channel (E0 0.9682458366, KAPPA x 4 -- the only P / L differences in hydrogen F0).
import os, re, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); ph, O = sys.argv[1], sys.argv[2]
J = [x.strip() for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-978', 'runs', 'jobs978.py'), ph, O], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip().startswith('q100s2_')]
def sub(x, kv):
    for k, v in kv.items(): x = re.sub(rf'(?<= ){k}=\S+', f'{k}={v}', x)
    return x
L = []
for x in J:
    nm = x.split()[0]; x = x.replace('q100s2_', 'A_')
    x += ' RADANG=1'; L.append(x)
    if ph == '1' or nm.startswith('q100s2_L_'): continue
    if '_F0_' not in nm:
        k = float(re.search(r' KAPPA=(\S+)', x).group(1)); y = sub(x, {'E0': '0.9682458366', 'KAPPA': f'{4 * k:.9e}'})
        L.append(y.replace('A_P_', 'A_L_', 1).replace('_L3_q10_k10', '_L1_q10_k40', 1))
for i, x in enumerate(L):
    if ph == '2': L[i] = re.sub(r'(RADIN=\S*/)q100s2_', r'\1A_', x); L[i] = re.sub(r'(?<=[=,])(\S*?/)q100s2_S_', r'\1A_S_', L[i])
    else: L[i] = re.sub(r'(RADOUT=\S*/)q100s2_', r'\1A_', x)
print('\n'.join(L))
