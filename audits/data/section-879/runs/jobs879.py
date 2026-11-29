# Audit 879: job list (name then env assignments; no trailing spaces).  local878.cpp unchanged: CLOCK 3, OMEGA 0, MODE 0.
import math
MH = 1836.15267343; PS = 'M1=1 G1=2.00231930436'
def mu(sp): m1 = 1 if sp == 'P' else MH; return m1 / (m1 + 1)
CH = {'F0': 'MS1=-0.5 MS2=0.5', 'F1': 'MS1=0.5 MS2=0.5', 'pPs': 'MS1=-0.5 MS2=0.5', 'oPs': 'MS1=0.5 MS2=0.5', '': ''}
L = []
def job(name, sp, n, e, w, ch, dx=None, extra=''):
    N0 = n + 0.02; T = 2 * math.pi * N0 ** 3 / mu(sp); tend = 6000 * T if n == 1 else 1e5; dx = w / 5 if dx is None else dx
    s = f"{name} {PS + ' ' if sp == 'P' else ''}CLOCK=3 OMEGA=0 N0={N0:.2f} E0={e} W={w} DX={dx:.4f} TEND={tend:.0f} {CH[ch]} {extra}"
    L.append(' '.join(s.split()))
for arm, e, wH in (('O', 0, 2.0), ('W', 0, 1.8), ('E', 0.85, 2.0), ('R', 0.95, 2.0)):
    for n in (1, 2):
        for ch in ('F0', 'F1'): job(f"{arm}_H{n}_{ch}", 'H', n, e, wH, ch)
        for ch in ('pPs', 'oPs'): job(f"{arm}_P{n}_{ch}", 'P', n, e, 2 * wH, ch)
job('K', 'H', 1, 0.85, 2.0, '', extra='KAPPA=0')
job('D', 'H', 1, 0.85, 2.0, 'F0', dx=0.2)
# longest first (n = 2, then eccentric)
L.sort(key=lambda s: (-('N0=2' in s), -float(s.split('E0=')[1].split()[0]), s))
print('\n'.join(L))
