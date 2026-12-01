# Audit 906 (L3: MODE 1 base program with returns, imported L = l + 1/2): job list (name then env assignments; no trailing spaces).
# Program ../section-904/local904.cpp, D3 0.  States (n, L): (1, 1/2), (2, 1/2), (2, 3/2), (3, 1/2), (3, 3/2), (3, 5/2); E0 = sqrt(1 - L^2 / n^2).
# HZ / PZ: no spin, 6 states; HF / PF: F=0, F=1 / p-Ps, o-Ps, states n <= 2; k 0.5 / 1 / 2.
import math
PS = 'M1=1 G1=2.00231930436'
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
MS = {'Z': (0, 0), 'F0': (-0.5, 0.5), 'F1': (0.5, 0.5), 'pPs': (-0.5, 0.5), 'oPs': (0.5, 0.5)}
ST = ((1, 1), (2, 1), (2, 3), (3, 1), (3, 3), (3, 5))   # (n, 2L)
KS = ((0.5, 'k05'), (1, 'k10'), (2, 'k20'))
L = []
def job(sp, ch, n, l2, k, kt):
    w = 2.0 if sp == 'H' else 4.0; ms = MS[ch]; e = math.sqrt(1 - (l2 / 2) ** 2 / n ** 2)
    s = (f"{sp}_{ch}_n{n}_L{l2}_{kt} {PS if sp == 'P' else ''} MODE=1 EFIX=1 CANON=1 DIAG=1 XRET=1 LL=1 SRET=1 SAVG=1 CLOCK=3 OMEGA=0 C=137"
         f" N0={n:.2f} E0={e:.10f} W={w} DX={w / 5:.4f} TEND=60000 RR=0 GBAL=0 RCUT={0.05 if sp == 'H' else 0.1} MS1={ms[0]} MS2={ms[1]}"
         f" KAPPA={-0.2 * k * 1e-6 / MU[sp]:.9e}")
    L.append(' '.join(s.split()))
for sp, chs in (('H', ('Z', 'F0', 'F1')), ('P', ('Z', 'pPs', 'oPs'))):
    for ch in chs:
        for n, l2 in ST:
            if ch != 'Z' and n > 2: continue
            for k, kt in KS: job(sp, ch, n, l2, k, kt)
print('\n'.join(L))
