# Audit 1279: job list (argv[1] = output dir with the 978 dumps).  Base: the 980 lines (971 D, short 972 / 973 setting, OMACT 1, RADW 1, RADWC = W, RADSUB 2).
# Z_<ch>_<k>: ZPF 1, ZSEED k (1..24), DELTA 0, ZDT 5;  K_<ch>: control ZPF 0, DELTA 0, ZDT 5;  E979_F0 / E1279_F0: equivalence (TEND 1300, local979 vs local1279 unset).
# TEND = TDRAG + 10 tau (tau = 1 / (FACC A_dyn) from 980): hydrogen 3300, Ps 5400.  Program per line in the first field (B979 / B1279).
import os, re, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); O = sys.argv[1]; M = 24
J = [x.strip() for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-980', 'runs', 'jobs980.py'), O], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
def sub(x, kv):
    for k, v in kv.items(): x, n = re.subn(rf'(?<= ){k}=\S+', f'{k}={v}', x); assert n == 1, (k, n)
    return x
CH = ['F0', 'F1', 'pPs', 'oPs']; TE = {'F0': 3300, 'F1': 3300, 'pPs': 5400, 'oPs': 5400}; L = []
for ch, x in zip(CH, J):
    assert f'_{ch}_' in x.split()[0], (ch, x.split()[0]); rest = ' '.join(x.split()[1:])
    base = sub(' ' + rest, {'TEND': TE[ch], 'DELTA': 0})
    for k in range(1, M + 1): L.append(f'Z_{ch}_{k:02d} B1279{base} ZPF=1 ZSEED={k} ZDT=5')
    L.append(f'K_{ch} B1279{base} ZPF=0 ZDT=5')
    if ch == 'F0': e = sub(' ' + rest, {'TEND': 1300}); L.append(f'E979_F0 B979{e}'); L.append(f'E1279_F0 B1279{e}')
print('\n'.join(L))
