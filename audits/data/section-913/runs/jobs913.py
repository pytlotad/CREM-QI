# Audit 913 (measurement without new physics: KAPPA 0, constant chi force q x KAPPA(k = 1), q 0 / 10 / 30 / 100; states (1,1/2), (2,1/2), (2,3/2)):
# job list (no trailing spaces).  Program ../section-904/local904.cpp, D3 0, + RCLK 1 MAS 1 CHIP 1.  Names as 910 with k tag 'k00'.
import math
PS = 'M1=1 G1=2.00231930436'
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
MS = {'Z': (0, 0), 'F0': (-0.5, 0.5), 'F1': (0.5, 0.5), 'pPs': (-0.5, 0.5), 'oPs': (0.5, 0.5)}
L = []
def job(arm, sp, ch, n, l2, q):
    w = 2.0 if sp == 'H' else 4.0; ms = MS[ch]; e = math.sqrt(1 - (l2 / 2) ** 2 / n ** 2); k1 = -0.2 * 1e-6 / MU[sp]
    s = (f"{arm}_{sp}_{ch}_n{n}_L{l2}_q{q}_k00 {PS if sp == 'P' else ''} MODE=1 EFIX=1 CANON=1 DIAG=1 XRET=1 LL=1 SRET=1 SAVG=1 CLOCK=3 OMEGA=0 C=137"
         f" N0={n:.2f} E0={e:.10f} W={w} DX={w / 5:.4f} TEND=60000 RR=0 GBAL=0 RCUT={0.05 if sp == 'H' else 0.1} MS1={ms[0]} MS2={ms[1]}"
         f" KAPPA=0 RCLK=1 MAS=1 CHIP=1 KAPR={q * k1:.9e}")
    L.append(' '.join(s.split()))
for sp, chs in (('H', ('Z', 'F0', 'F1')), ('P', ('pPs', 'oPs'))):
    for ch in chs:
        for n, l2 in ((2, 1), (1, 1), (2, 3)):
            for q in (0, 10, 30, 100): job('P' if sp == 'P' else ('Q' if ch == 'Z' else 'F'), sp, ch, n, l2, q)
print('\n'.join(L))
