# Audit 1156: blind L7 at W = a0/(2 mu) (H 0,5, Ps 1,0), DX = W/5, copy RADWC = W (q = 1), RADSUB 2.  Program ../local1153 (section-1153).
# argv[1] phase (1: 1s dumps, 978 q100s2 lines, TEND 8000, RADOUTS 4000,8000; 2: 2p, 1153 lines with SELFP 1, RADINS = phase-1 dumps), argv[2] out dir.
import os, re, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); ph, O = sys.argv[1], sys.argv[2]
def jl(*a): return [x.strip() for x in subprocess.run([sys.executable, *a], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
def sub(x, kv):
    for k, v in kv.items():
        assert re.search(rf'(?<= ){k}=\S+', x), k; x = re.sub(rf'(?<= ){k}=\S+', f'{k}={v}', x)
    return x
def wset(x):
    W0 = float(re.search(r' W=(\S+)', x).group(1)); W = W0 / 4   # 2 -> 0,5 (H), 4 -> 1,0 (Ps): a0/(2 mu)
    return sub(x, {'W': f'{W:.4f}', 'DX': f'{W / 5:.4f}', 'RADWC': f'{W:.4f}'})
L = []
if ph == '1':
    for x in jl(os.path.join(D, '..', '..', 'section-978', 'runs', 'jobs978.py'), '1', O):
        if not x.startswith('q100s2_'): continue
        ch = re.search(r'_(F0|F1|pPs|oPs)_n', x).group(1)
        L.append('W1_' + wset(sub(x, {'RADOUT': f'{O}/w05_S_{ch}'}))[len('q100s2_'):])
else:
    for x in jl(os.path.join(D, '..', '..', 'section-1153', 'runs', 'jobs1153.py'), O):
        if not x.startswith('S_'): continue
        ch = re.search(r'_(F0|F1|pPs|oPs)_n', x).group(1)
        L.append('W2_' + wset(sub(x, {'RADIN': f'{O}/w05_S_{ch}.0', 'RADINS': f'{O}/w05_S_{ch}.0,{O}/w05_S_{ch}.1'}))[2:])
print('\n'.join(L))
