# Audit 1426: byte / row controls of local1426 (new SPHI defaults).  Lines from jobs1325 (A = 2P, B R = 1S) and jobs1424 (hydrogen 1S, U0 1e-6).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(D, '../..')
def j1325(st): return subprocess.run([sys.executable, '-B', B + '/section-1325/runs/jobs1325.py', st, 'X'], capture_output=True, text=True, check=True).stdout.splitlines()
A = {l.split()[0]: ' '.join(x for x in l.split()[1:] if not x.startswith('DUMPF=')) for l in j1325('A')}
R = {l.split()[0]: ' '.join(l.split()[1:]) for l in j1325('B') if l.startswith('R_')}
ns = {}; exec(open(B + '/section-1424/runs/jobs1424.py').read().split('for v, sw')[0], ns); HB, MS = ns['HB'], ns['MS']
def tend(s, t): return ' '.join(x for x in s.split() if not x.startswith('TEND=')) + f' TEND={t}'
for f in ('F0', 'F1'): print(f'D2_A_H_{f} local1426 {A["A_H_" + f]}')                       # full TEND 2e5
for c in ('A_Ps_o', 'A_Ps_p'): print(f'D1n_{c} local1426 {tend(A[c], 2000)}'); print(f'D1o_{c} local1325c {tend(A[c], 2000)}')
for c in ('R_Ps_o', 'R_Ps_p'): print(f'D1n_{c} local1426 {tend(R[c], 2000)}'); print(f'D1o_{c} local1325c {tend(R[c], 2000)}')
for f in ('F0', 'F1'):
    print(f'D3n_{f} local1426 {HB} {MS[f]} TEND=2000'); print(f'D3o_{f} local1424 {HB} {MS[f]} SPSH=1 HFCS=1 TEND=2000')
    print(f'D4n_{f} local1426 {HB} {MS[f]} SPSH=0 HFCS=0 TEND=2000'); print(f'D4o_{f} local1325c {HB} {MS[f]} TEND=2000')
