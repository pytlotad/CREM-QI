# Audit 979: job list (argv[1] phase, argv[2] output dir).  Program local979.cpp.  975 lines (RADW 1) at q = 1: arm A (RADSUB 4), arm B (RADSUB 2, RADCUT 5).
# Phase 1: 1s (4 channels) TEND 8000, RADOUTS 4000, 8000.  Phase 2: 2p (4 channels) + 2s (F0), RADINS = 2 dumps, same q and RADSUB.
import os, re, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); ph, O = sys.argv[1], sys.argv[2]
def jl(*a): return [x.strip() for x in subprocess.run([sys.executable, *a], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
def sub(x, kv):
    for k, v in kv.items(): x = re.sub(rf'(?<= ){k}=\S+', f'{k}={v}', x)
    return x
TS = [4000, 8000]; CF = {'A': (1.0, 4, ''), 'B': (1.0, 2, ' RADCUT=5')}; L = []
J = {x.split()[0]: x for x in jl(os.path.join(D, '..', '..', 'section-975', 'runs', 'jobs975.py'), ph, O)}
for cn, (q, sb, ex) in CF.items():
    for nm, x in J.items():
        ch = re.search(r'_(F0|F1|pPs|oPs)_n', nm).group(1); W = float(re.search(r' W=(\S+)', x).group(1)); wc = f'{q * W:.4f}'
        if ph == '1':
            y = sub(x, {'TEND': 8000, 'RADOUT': f'{O}/{cn}_S_{ch}', 'RADOUTS': ','.join(map(str, TS))})
        else:
            y = sub(x, {'RADIN': f'{O}/{cn}_S_{ch}.0', 'RADINS': ','.join(f'{O}/{cn}_S_{ch}.{k}' for k in range(len(TS)))})
        L.append(f'{cn}_{y} RADWC={wc} RADSUB={sb}{ex}')
print('\n'.join(L))
