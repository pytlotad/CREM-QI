# Audit 877: job list (one line per run: name then env assignments; no trailing spaces).  MODE 0 throughout.
import math
MH = 1836.15267343; PS = 'M1=1 G1=2.00231930436'; C137 = 137.035999084
def T(sp, n0): m1 = 1 if sp == 'P' else MH; return 2 * math.pi * n0 ** 3 * (m1 + 1) / m1
SPIN = {'H': (('F0', 'MS1=-0.5 MS2=0.5'), ('F1', 'MS1=0.5 MS2=0.5')), 'P': (('pPs', 'MS1=-0.5 MS2=0.5'), ('oPs', 'MS1=0.5 MS2=0.5'))}
L = []
def job(name, sp, n, rr, c, tend, extra=''):
    L.append(f"{name} E0=0 RR={rr} C={c} {PS + ' ' if sp == 'P' else ''}N0={n + 0.02:.2f} TEND={tend:.0f} {extra}".strip())
for sp in ('H', 'P'):
    for n in (1, 2):
        job(f"R_{sp}{n}", sp, n, 1, 10.0, (20 if n == 1 else 80) * T(sp, n + 0.02), 'KAPPA=0')
        job(f"P_{sp}{n}", sp, n, 1, C137, 4e4)
        for ch, ms in SPIN[sp]: job(f"F_{sp}{n}_{ch}", sp, n, 2, C137, 4e4, ms)
        job(f"Fk_{sp}{n}", sp, n, 2, 10.0, 4e4)
        job(f"T_{sp}{n}", sp, n, 2, 10.0, 4e4, 'KAPPA=0')
L.sort(key=lambda l: -float(l.split('TEND=')[1].split()[0]) * (4 if 'RR=2' in l else 1))
print('\n'.join(L))
