# Audit 976: job list (argv[1] phase, argv[2] output dir).  Program local976.cpp.  975 lines (RADW 1) with RADWC = W x (1/4, 1/2, 3/4).
# Phase 1: 1s (4 channels) TEND 18000, RADOUTS 6000, 12000, 18000.  Phase 2: 2p (4 channels) + 2s (F0), RADINS = 3 dumps, same RADWC.
import os, re, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); ph, O = sys.argv[1], sys.argv[2]
def jl(*a): return [x.strip() for x in subprocess.run([sys.executable, *a], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
def sub(x, kv):
    for k, v in kv.items(): x = re.sub(rf'(?<= ){k}=\S+', f'{k}={v}', x)
    return x
TS = [6000, 12000, 18000]; QS = {'q25': 0.25, 'q50': 0.5, 'q75': 0.75}; L = []
J = {x.split()[0]: x for x in jl(os.path.join(D, '..', '..', 'section-975', 'runs', 'jobs975.py'), ph, O)}
for qn, q in QS.items():
    for nm, x in J.items():
        ch = re.search(r'_(F0|F1|pPs|oPs)_n', nm).group(1); W = float(re.search(r' W=(\S+)', x).group(1)); wc = f'{q * W:.4f}'
        if ph == '1':
            y = sub(x, {'TEND': 18000, 'RADOUT': f'{O}/{qn}_S_{ch}', 'RADOUTS': ','.join(map(str, TS))})
        else:
            y = sub(x, {'RADIN': f'{O}/{qn}_S_{ch}.0', 'RADINS': ','.join(f'{O}/{qn}_S_{ch}.{k}' for k in range(len(TS)))})
        L.append(f'{qn}_{y} RADWC={wc}')
print('\n'.join(L))
