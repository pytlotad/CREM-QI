# Audit 1132: 10 blind runs of local1132 (CHISP) on LANGER orbits at the guidance of 1124 (W 0.4, KAPPA = KAPR = -2.499e-5, SRET 0, TEND 50 000), from job N of 1124.
# CHISP 0 (no spin term in the chi clock): L1S 1S L 1/2, L2S 2S L 1/2, L2PM / L2PP 2P L 3/2 with MS2 -1/2 / +1/2.  Control K2PM: L2PM with CHISP 1.
import os, subprocess, sys, math
D = os.path.dirname(os.path.abspath(__file__)); o = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1124', 'runs', 'jobs1124.py')], capture_output=True, text=True, check=True).stdout.splitlines()
def sub(s, a, b): assert s.count(a) == 1, (a, s); return s.replace(a, b)
MSP = {'F0': 'MS1=-0.5 MS2=0.5', 'F1': 'MS1=0.5 MS2=0.5'}; MSM = {'F0': 'MS1=0.5 MS2=-0.5', 'F1': 'MS1=-0.5 MS2=-0.5'}; tun = 'N0=2.0006454 E0=0.866118191869'
ST = (('L1S', 1, .5, 0, 0), ('L2S', 2, .5, 0, 0), ('L2PM', 2, 1.5, 0, 0), ('L2PP', 2, 1.5, 1, 0), ('K2PM', 2, 1.5, 0, 1))
for ch in ('F0', 'F1'):
    n = [l for l in o if l.startswith('N_' + ch + ' ')][0].split(' ', 1)[1]
    for nm, N, L, p, cs in ST:
        s = sub(n, MSM[ch], MSP[ch]) if p else n; print(f'{nm}_{ch} ' + sub(s, tun, f'N0={N:.1f} E0={math.sqrt(1 - (L / N) ** 2):.10f}') + f' CHISP={cs}')
