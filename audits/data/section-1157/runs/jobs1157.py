# Audit 1157: blind track-1116 2P at W = a0/(2 mu) = 0.5, DX = W/5 = 0.1 (local1107 unchanged).  N: 2P1/2 (jobs1111 N, to 1e6), P: 2P3/2 (jobs1114 P, to 1e6).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
def jl(p): return subprocess.run([sys.executable, '-B', p], capture_output=True, text=True, check=True).stdout.splitlines()
L = [l for l in jl(os.path.join(D, '..', '..', 'section-1111', 'runs', 'jobs1111.py')) if l.startswith('N_')] + [l for l in jl(os.path.join(D, '..', '..', 'section-1114', 'runs', 'jobs1114.py')) if l.startswith('P_')]
for l in L:
    assert l.count(' W=0.25 ') == 1 and l.count(' DX=0.05 ') == 1 and l.endswith('TEND=1000000'), l[:30]
    print(l.replace(' W=0.25 ', ' W=0.5 ').replace(' DX=0.05 ', ' DX=0.1 '))
