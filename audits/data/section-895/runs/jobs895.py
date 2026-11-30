# Audit 895: job list (name then env assignments; no trailing spaces).  Program ../local895.cpp (= local894 + XRET), EFIX 1, CANON 1, DIAG 1.
# K: kappa 0, XRET 0 / 1 / -1, orbits c, e6, e2 (dissipation rate).  B: XRET 1, the 894 lock matrix (circular k 1; ellipses k 0.5 / 1 / 2).
PS = 'M1=1 G1=2.00231930436'
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
CH = {'H': {'Z': (0, 0), 'F0': (-0.5, 0.5), 'F1': (0.5, 0.5)}, 'P': {'Z': (0, 0), 'pPs': (-0.5, 0.5), 'oPs': (0.5, 0.5)}}
L = []
def job(name, sp, ms, n, e, kap, tend, x):
    w = 2.0 if sp == 'H' else 4.0
    s = (f"{name} {PS if sp == 'P' else ''} MODE=1 EFIX=1 CANON=1 DIAG=1 XRET={x} CLOCK=3 OMEGA=0 C=137 N0={n:.2f} E0={e} W={w} DX={w / 5:.4f} TEND={tend}"
         f" RR=0 GBAL=0 RCUT={0.3 if sp == 'H' else 0.6} MS1={ms[0]} MS2={ms[1]} KAPPA={kap}")
    L.append(' '.join(s.split()))
ORB = {'c': (1, 0.0), 'e6': (1, 0.6), 'e2': (2, 0.8660254)}
TK = {('H', 1): 1200, ('H', 2): 6000, ('P', 1): 2400, ('P', 2): 12000}
for x, xt in ((0, 'x0'), (1, 'x1'), (-1, 'xm')):
    for sp in ('P', 'H'):
        for o, (n, e) in ORB.items():
            for ch, ms in CH[sp].items(): job(f"K_{sp}_{ch}_{o}_{xt}", sp, ms, n, e, 0, TK[(sp, n)], x)
KS = ((0.5, 'k05'), (1, 'k10'), (2, 'k20'))
kap = lambda sp, k: f"{-0.2 * k * 1e-6 / MU[sp]:.9e}"
for sp, tg in (('P', 'P'), ('H', 'W')):
    for ch, ms in CH[sp].items():
        for k, kt in KS: job(f"{tg}2_{ch}_{kt}", sp, ms, 2, 0.8660254, kap(sp, k), 60000, 1)
for sp, tg in (('P', 'P'), ('H', 'W')):
    for ch, ms in CH[sp].items():
        for k, kt in KS: job(f"{tg}1_{ch}_{kt}", sp, ms, 1, 0.6, kap(sp, k), 60000, 1)
for sp, tg in (('P', 'CP'), ('H', 'C')):
    for ch, ms in CH[sp].items(): job(f"{tg}_{ch}", sp, ms, 1, 0.0, kap(sp, 1), 60000, 1)
print('\n'.join(L))
