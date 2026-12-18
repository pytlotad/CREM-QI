# Audit 1124 stage 2: blind runs of local1107 (unchanged) at ONE guidance (W*, U0 from out/sel1124.txt): KAPPA = KAPR = -U0, SRET 0, TEND 50 000.
# S1: 1S (N0 1, E0 0.8660254038), spins as 2P1/2 of 1119 (F0 .5/-.5, F1 -.5/-.5).  S1K: control, chi off (KAPR 0).  S2: 2S (N0 2, E0 0.9682458366).
# N: 2P1/2 as 1119 C200 (tuned start of 1111 N).  P: 2P3/2 as 1111 P (SRET 1 -> 0).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(D, '..', '..')
sel = [l for l in open(os.path.join(D, '..', 'out', 'sel1124.txt')) if l.startswith('WSTAR')][0].split(); W, U = float(sel[1]), float(sel[3])
j19 = subprocess.run([sys.executable, '-B', os.path.join(X, 'section-1119', 'runs', 'jobs1119.py')], capture_output=True, text=True, check=True).stdout.splitlines()
j11 = subprocess.run([sys.executable, '-B', os.path.join(X, 'section-1111', 'runs', 'jobs1111.py')], capture_output=True, text=True, check=True).stdout.splitlines()
def sub(s, a, b): assert s.count(a) == 1, (a, s); return s.replace(a, b)
for ch in ('F0', 'F1'):
    c = [l for l in j19 if l.startswith('C200_' + ch)][0].split(' ', 1)[1]; c = sub(c, ' W=0.25 ', f' W={W} '); c = sub(c, 'KAPPA=-4.004505e-07', f'KAPPA={-U:.6e}'); c = sub(c, 'KAPR=-9.140000e-06', f'KAPR={-U:.6e}')
    tun = 'N0=2.0006454 E0=0.866118191869'
    print(f'N_{ch} {c}'); print(f'S1_{ch} ' + sub(c, tun, 'N0=1.0 E0=0.8660254038')); print(f'S1K_{ch} ' + sub(sub(c, tun, 'N0=1.0 E0=0.8660254038'), f'KAPR={-U:.6e}', 'KAPR=0'))
    print(f'S2_{ch} ' + sub(c, tun, 'N0=2.0 E0=0.9682458366'))
    p = [l for l in j11 if l.startswith('P_' + ch)][0].split(' ', 1)[1]; p = sub(p, ' SRET=1 ', ' SRET=0 '); p = sub(p, ' W=0.25 ', f' W={W} '); p = sub(p, 'KAPPA=-2e-07', f'KAPPA={-U:.6e}'); p = sub(p, 'KAPR=-2e-07', f'KAPR={-U:.6e}')
    print(f'P_{ch} ' + p.rsplit(' TEND=', 1)[0] + ' TEND=50000')
