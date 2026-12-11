# Audit 982: job list (argv[1] output dir with the 978 dumps q100s2_S_<ch>.0/.1).  Program local982.cpp.  978 q100s2 phase-2 lines (RADW 1, RADWC = W,
# RADSUB 2, TSEED 1000, TEND 2600).  Y: RADSYM 1 for 2p (P) and 2s (L) in 4 channels (L for F1 / pPs / oPs from the P line: E0 0.9682458366, KAPPA x 4,
# as in 981).  Z: RADSYM 2 for 2p in 4 channels.
import os, re, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); O = sys.argv[1]
J = [x.strip() for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-978', 'runs', 'jobs978.py'), '2', O], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip().startswith('q100s2_')]
def sub(x, kv):
    for k, v in kv.items(): x = re.sub(rf'(?<= ){k}=\S+', f'{k}={v}', x)
    return x
L = []
for x in J:
    nm = x.split()[0]; y = x.replace('q100s2_', 'Y_', 1) + ' RADSYM=1'; L.append(y)
    if nm.startswith('q100s2_P_'):
        if '_F0_' not in nm:
            k = float(re.search(r' KAPPA=(\S+)', y).group(1)); L.append(sub(y, {'E0': '0.9682458366', 'KAPPA': f'{4 * k:.9e}'}).replace('Y_P_', 'Y_L_', 1).replace('_L3_q10_k10', '_L1_q10_k40', 1))
        L.append(x.replace('q100s2_', 'Z_', 1) + ' RADSYM=2')
print('\n'.join(L))
