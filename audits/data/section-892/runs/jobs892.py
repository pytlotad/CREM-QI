# Audit 892: job list (name then env assignments; no trailing spaces).  Program ../section-888/local888.cpp unchanged.
# MODE 1 static elliptic locks at kappa = k x default (k 0.5 / 1 / 2); hydrogen n = 2 k 1 = archive 890 B.
PS = 'M1=1 G1=2.00231930436'
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
CH = {'H': {'Z': (0, 0), 'F0': (-0.5, 0.5), 'F1': (0.5, 0.5)}, 'P': {'Z': (0, 0), 'pPs': (-0.5, 0.5), 'oPs': (0.5, 0.5)}}
L = []
def job(name, sp, ms, n, e, k, tend):
    w = 2.0 if sp == 'H' else 4.0
    s = (f"{name} {PS if sp == 'P' else ''} MODE=1 CLOCK=3 OMEGA=0 C=137 N0={n:.2f} E0={e} W={w} DX={w / 5:.4f} TEND={tend} RR=0 GBAL=0"
         f" RCUT={0.3 if sp == 'H' else 0.6} MS1={ms[0]} MS2={ms[1]} KAPPA={-0.2 * k * 1e-6 / MU[sp]:.9e}")
    L.append(' '.join(s.split()))
for ch, ms in CH['P'].items():   # long Ps n = 2 first
    for k, kt in ((0.5, 'k05'), (1, 'k10'), (2, 'k20')): job(f"P2_{ch}_{kt}", 'P', ms, 2, 0.8660254, k, 150000)
for sp, tag in (('H', 'W'), ('P', 'P')):
    for ch, ms in CH[sp].items():
        for k, kt in ((0.5, 'k05'), (1, 'k10'), (2, 'k20')):
            job(f"{tag}1_{ch}_{kt}", sp, ms, 1, 0.6, k, 60000)
            if sp == 'H' and k != 1: job(f"W2_{ch}_{kt}", sp, ms, 2, 0.8660254, k, 60000)
print('\n'.join(L))
