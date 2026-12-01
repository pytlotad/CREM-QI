# Audit 899: job list (name then env assignments; no trailing spaces).  Program ../local899.cpp (= local897 + SRET), MODE 1, EFIX 1, CANON 1, DIAG 1, XRET 1.
# S: LL 1 SRET 1, 895 B matrix (W2 / P2, W1 / P1 at k 0.5 / 1 / 2, C / CP at k 1).  K: kappa 0, LL 1 SRET 1; K0: LL 1 SRET 0 (Z).  N: Ps LL 1 SRET 0, k 1.
PS = 'M1=1 G1=2.00231930436'
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
CH = {'H': {'Z': (0, 0), 'F0': (-0.5, 0.5), 'F1': (0.5, 0.5)}, 'P': {'Z': (0, 0), 'pPs': (-0.5, 0.5), 'oPs': (0.5, 0.5)}}
L = []
def job(name, sp, ms, n, e, kap, tend, sret):
    w = 2.0 if sp == 'H' else 4.0
    s = (f"{name} {PS if sp == 'P' else ''} MODE=1 EFIX=1 CANON=1 DIAG=1 XRET=1 LL=1 SRET={sret} CLOCK=3 OMEGA=0 C=137 N0={n:.2f} E0={e} W={w} DX={w / 5:.4f}"
         f" TEND={tend} RR=0 GBAL=0 RCUT={0.3 if sp == 'H' else 0.6} MS1={ms[0]} MS2={ms[1]} KAPPA={kap}")
    L.append(' '.join(s.split()))
ORB = {'c': (1, 0.0), 'e6': (1, 0.6), 'e2': (2, 0.8660254)}
TK = {('H', 1): 1200, ('H', 2): 6000, ('P', 1): 2400, ('P', 2): 12000}
KS = ((0.5, 'k05'), (1, 'k10'), (2, 'k20'))
kap = lambda sp, k: f"{-0.2 * k * 1e-6 / MU[sp]:.9e}"
for sp, tg in (('P', 'P'), ('H', 'W')):
    for ch, ms in CH[sp].items():
        for k, kt in KS: job(f"S_{tg}2_{ch}_{kt}", sp, ms, 2, 0.8660254, kap(sp, k), 60000, 1)
for sp, tg in (('P', 'P'), ('H', 'W')):
    for ch, ms in CH[sp].items():
        for k, kt in KS: job(f"S_{tg}1_{ch}_{kt}", sp, ms, 1, 0.6, kap(sp, k), 60000, 1)
for sp, tg in (('P', 'CP'), ('H', 'C')):
    for ch, ms in CH[sp].items(): job(f"S_{tg}_{ch}", sp, ms, 1, 0.0, kap(sp, 1), 60000, 1)
for sret, at in ((1, 'K'), (0, 'K0')):
    for sp in ('P', 'H'):
        for o, (n, e) in ORB.items(): job(f"{at}_{sp}_Z_{o}", sp, (0, 0), n, e, 0, TK[(sp, n)], sret)
for ch, ms in CH['P'].items():
    job(f"N_P2_{ch}_k10", 'P', ms, 2, 0.8660254, kap('P', 1), 60000, 0); job(f"N_P1_{ch}_k10", 'P', ms, 1, 0.6, kap('P', 1), 60000, 0)
    job(f"N_CP_{ch}", 'P', ms, 1, 0.0, kap('P', 1), 60000, 0)
print('\n'.join(L))
