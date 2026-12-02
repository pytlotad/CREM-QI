# Audit 907 (L 1/2 states in MODE 1): job list (name then env assignments; no trailing spaces).  Program ../section-904/local904.cpp, D3 0.
# Arms: B (906 byte check), W (H Z/F0/F1, (1,1/2),(2,1/2), W 1.0/0.5), D (H (2,3/2) W 0.5), T (H Z (3,1/2),(3,3/2), W 2.0/0.5, TEND 1.2e5),
# P (Ps Z/pPs/oPs, (1,1/2),(2,1/2), W 1.0).  DX = W / 5.  k 0.5 / 1 / 2.
import math
PS = 'M1=1 G1=2.00231930436'
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
MS = {'Z': (0, 0), 'F0': (-0.5, 0.5), 'F1': (0.5, 0.5), 'pPs': (-0.5, 0.5), 'oPs': (0.5, 0.5)}
KS = ((0.5, 'k05'), (1, 'k10'), (2, 'k20'))
WT = {2.0: 'W20', 1.0: 'W10', 0.5: 'W05'}
L = []
def job(arm, sp, ch, n, l2, k, kt, w, tend):
    ms = MS[ch]; e = math.sqrt(1 - (l2 / 2) ** 2 / n ** 2)
    s = (f"{arm}_{sp}_{ch}_n{n}_L{l2}_{WT[w]}_{kt} {PS if sp == 'P' else ''} MODE=1 EFIX=1 CANON=1 DIAG=1 XRET=1 LL=1 SRET=1 SAVG=1 CLOCK=3 OMEGA=0 C=137"
         f" N0={n:.2f} E0={e:.10f} W={w} DX={w / 5:.4f} TEND={tend} RR=0 GBAL=0 RCUT={0.05 if sp == 'H' else 0.1} MS1={ms[0]} MS2={ms[1]}"
         f" KAPPA={-0.2 * k * 1e-6 / MU[sp]:.9e}")
    L.append(' '.join(s.split()))
job('B', 'H', 'Z', 1, 1, 1, 'k10', 2.0, 60000)
for n, l2 in ((3, 1), (3, 3)):
    for w in (2.0, 0.5):
        for k, kt in KS: job('T', 'H', 'Z', n, l2, k, kt, w, 120000)
for ch in ('Z', 'F0', 'F1'):
    for n, l2 in ((1, 1), (2, 1)):
        for w in (1.0, 0.5):
            for k, kt in KS: job('W', 'H', ch, n, l2, k, kt, w, 60000)
    for k, kt in KS: job('D', 'H', ch, 2, 3, k, kt, 0.5, 60000)
for ch in ('Z', 'pPs', 'oPs'):
    for n, l2 in ((1, 1), (2, 1)):
        for k, kt in KS: job('P', 'P', ch, n, l2, k, kt, 1.0, 60000)
print('\n'.join(L))
