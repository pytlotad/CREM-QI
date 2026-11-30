# Audit 894: job list (name then env assignments; no trailing spaces).  Program ../local894.cpp, EFIX 1, CANON 1, DIAG 1.
# MODE 1 static locks: circular n = 1 (k 1) and ellipses n = 1 e 0.6 / n = 2 e 0.866 (k 0.5 / 1 / 2), hydrogen and Ps, 3 channels each.
PS = 'M1=1 G1=2.00231930436'
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
CH = {'H': {'Z': (0, 0), 'F0': (-0.5, 0.5), 'F1': (0.5, 0.5)}, 'P': {'Z': (0, 0), 'pPs': (-0.5, 0.5), 'oPs': (0.5, 0.5)}}
L = []
def job(name, sp, ms, n, e, k):
    w = 2.0 if sp == 'H' else 4.0
    s = (f"{name} {PS if sp == 'P' else ''} MODE=1 EFIX=1 CANON=1 DIAG=1 CLOCK=3 OMEGA=0 C=137 N0={n:.2f} E0={e} W={w} DX={w / 5:.4f} TEND=60000 RR=0 GBAL=0"
         f" RCUT={0.3 if sp == 'H' else 0.6} MS1={ms[0]} MS2={ms[1]} KAPPA={-0.2 * k * 1e-6 / MU[sp]:.9e}")
    L.append(' '.join(s.split()))
KS = ((0.5, 'k05'), (1, 'k10'), (2, 'k20'))
for sp, tg in (('H', 'W'), ('P', 'P')):
    for ch, ms in CH[sp].items():
        for k, kt in KS: job(f"{tg}2_{ch}_{kt}", sp, ms, 2, 0.8660254, k)
for sp, tg in (('H', 'W'), ('P', 'P')):
    for ch, ms in CH[sp].items():
        for k, kt in KS: job(f"{tg}1_{ch}_{kt}", sp, ms, 1, 0.6, k)
for sp, tg in (('H', 'C'), ('P', 'CP')):
    for ch, ms in CH[sp].items(): job(f"{tg}_{ch}", sp, ms, 1, 0.0, 1)
print('\n'.join(L))
