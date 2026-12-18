# Audit 1129: 10 blind runs of local1107 (unchanged), n = 3 under the rule L = l + 1/2 + m_s (variant b), guidance of 1124 (W 0.4, KAPPA = KAPR = -2.499e-5,
# SRET 0, TEND 50 000), from job N of 1124, nominal starts.  m_s +1/2: F0 MS1 -.5 MS2 .5, F1 .5 .5;  m_s -1/2: F0 .5 -.5, F1 -.5 -.5.
import os, subprocess, sys, math
D = os.path.dirname(os.path.abspath(__file__)); o = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1124', 'runs', 'jobs1124.py')], capture_output=True, text=True, check=True).stdout.splitlines()
def sub(s, a, b): assert s.count(a) == 1, (a, s); return s.replace(a, b)
MSP = {'F0': 'MS1=-0.5 MS2=0.5', 'F1': 'MS1=0.5 MS2=0.5'}; MSM = {'F0': 'MS1=0.5 MS2=-0.5', 'F1': 'MS1=-0.5 MS2=-0.5'}; tun = 'N0=2.0006454 E0=0.866118191869'
ST = (('T3S', 1, MSP), ('T3P1', 1, MSM), ('T3P3', 2, MSP), ('T3D3', 2, MSM), ('T3D5', 3, MSP))
for ch in ('F0', 'F1'):
    n = [l for l in o if l.startswith('N_' + ch + ' ')][0].split(' ', 1)[1]
    for nm, L, ms in ST: print(f'{nm}_{ch} ' + sub(sub(n, MSM[ch], ms[ch]) if ms is MSP else n, tun, f'N0=3.0 E0={math.sqrt(1 - (L / 3) ** 2):.10f}'))
