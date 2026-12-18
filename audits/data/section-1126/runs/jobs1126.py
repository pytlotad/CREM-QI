# Audit 1126: 6 blind runs of local1107 (unchanged) at the guidance of 1124 (W 0.4, KAPPA = KAPR = -2.499e-5, SRET 0, TEND 50 000), from job N of 1124.
# C1P: 1S as L = 1 circular (N0 1, E0 0), electron spin MS2 +1/2 (F0 -.5/+.5, F1 +.5/+.5 as 2P3/2).  C1M: same orbit, MS2 -1/2 (F0 .5/-.5, F1 -.5/-.5).
# S2P: 2S as L = 1 (orbit and tuned start of 2P1/2 job N), MS2 +1/2.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); o = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1124', 'runs', 'jobs1124.py')], capture_output=True, text=True, check=True).stdout.splitlines()
def sub(s, a, b): assert s.count(a) == 1, (a, s); return s.replace(a, b)
MSP = {'F0': 'MS1=-0.5 MS2=0.5', 'F1': 'MS1=0.5 MS2=0.5'}; MSM = {'F0': 'MS1=0.5 MS2=-0.5', 'F1': 'MS1=-0.5 MS2=-0.5'}; tun = 'N0=2.0006454 E0=0.866118191869'
for ch in ('F0', 'F1'):
    n = [l for l in o if l.startswith('N_' + ch + ' ')][0].split(' ', 1)[1]; n = sub(n, ' W=0.4 ', ' W=0.4 ')
    print(f'C1P_{ch} ' + sub(sub(n, MSM[ch], MSP[ch]), tun, 'N0=1.0 E0=0.0')); print(f'C1M_{ch} ' + sub(n, tun, 'N0=1.0 E0=0.0')); print(f'S2P_{ch} ' + sub(n, MSM[ch], MSP[ch]))
