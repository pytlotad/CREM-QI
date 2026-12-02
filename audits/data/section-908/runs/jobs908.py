# Audit 908 (L hold in MODE 1 by the power-free radial chi clock): job list (name then env assignments; no trailing spaces).
# Program ../section-904/local904.cpp, D3 0, + RCLK 1 MAS 1 CHIP 1; KAPR = q x KAPPA(k = 1), fixed within a k series.
import math
PS = 'M1=1 G1=2.00231930436'
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
MS = {'Z': (0, 0), 'F0': (-0.5, 0.5), 'F1': (0.5, 0.5), 'pPs': (-0.5, 0.5), 'oPs': (0.5, 0.5)}
KS = ((0.5, 'k05'), (1, 'k10'), (2, 'k20'))
QT = {300: 'q300', 3000: 'q3000', 30000: 'q30000'}
L = []
def job(arm, sp, ch, n, l2, q, k, kt):
    w = 2.0 if sp == 'H' else 4.0; ms = MS[ch]; e = math.sqrt(1 - (l2 / 2) ** 2 / n ** 2); k1 = -0.2 * 1e-6 / MU[sp]
    chi = f"RCLK=1 MAS=1 CHIP=1 KAPR={q * k1:.9e}" if q else ''
    s = (f"{arm}_{sp}_{ch}_n{n}_L{l2}_{QT.get(q, 'q0')}_{kt} {PS if sp == 'P' else ''} MODE=1 EFIX=1 CANON=1 DIAG=1 XRET=1 LL=1 SRET=1 SAVG=1 CLOCK=3 OMEGA=0 C=137"
         f" N0={n:.2f} E0={e:.10f} W={w} DX={w / 5:.4f} TEND=60000 RR=0 GBAL=0 RCUT={0.05 if sp == 'H' else 0.1} MS1={ms[0]} MS2={ms[1]}"
         f" KAPPA={k * k1:.9e} {chi}")
    L.append(' '.join(s.split()))
job('B', 'H', 'Z', 1, 1, 0, 1, 'k10')
job_T = [('T', 'H', 'Z', 3, 1, 3000)]
for a in job_T:
    for k, kt in KS: job(*a, k, kt)
for q in (300, 3000, 30000):
    for n, l2 in ((1, 1), (2, 1)):
        for k, kt in KS: job('Q', 'H', 'Z', n, l2, q, k, kt)
for ch in ('F0', 'F1'):
    for q in (3000, 30000):
        for n, l2 in ((1, 1), (2, 1)):
            for k, kt in KS: job('F', 'H', ch, n, l2, q, k, kt)
for ch in ('Z', 'F0', 'F1'):
    for k, kt in KS: job('D', 'H', ch, 2, 3, 3000, k, kt)
for ch in ('Z', 'pPs', 'oPs'):
    for n, l2 in ((1, 1), (2, 1)):
        for k, kt in KS: job('P', 'P', ch, n, l2, 3000, k, kt)
print('\n'.join(L))
