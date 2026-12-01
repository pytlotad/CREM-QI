# Audit 897 (L1): job list (name then env assignments; no trailing spaces).  Program ../local897.cpp (= local895 + RCLK / MAS / KAPR), MODE 0.
# A: RCLK 1 MAS 1 k 1 (n 1, 2 x 5 e x 6 channels; n 3 x 5 e x H Z, Ps Z).  B: RCLK 1 MAS 0 k 1 (n 1, 2 x 5 e x 6 channels).
# T: RCLK 2 MAS 1 k 1 (n 1, 2 x 5 e x H Z, Ps Z).  E: RCLK 1 MAS 1 k 0.5 / 2 (n 1, 2 x 5 e x H Z, Ps Z).
PS = 'M1=1 G1=2.00231930436'
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
CH = {'H': {'Z': (0, 0), 'F0': (-0.5, 0.5), 'F1': (0.5, 0.5)}, 'P': {'Z': (0, 0), 'pPs': (-0.5, 0.5), 'oPs': (0.5, 0.5)}}
ES = (('e0', 0.0), ('e3', 0.3), ('e6', 0.6), ('e8', 0.8), ('e9', 0.9))
L = []
def job(name, sp, ms, n, e, k, rclk, mas):
    w = 2.0 if sp == 'H' else 4.0; kap = f"{-0.2 * k * 1e-6 / MU[sp]:.9e}"
    s = (f"{name} {PS if sp == 'P' else ''} MODE=0 CLOCK=3 OMEGA=0 C=137 N0={n:.2f} E0={e} W={w} DX={w / 5:.4f} TEND=60000"
         f" RR=0 GBAL=0 RCUT={0.05 if sp == 'H' else 0.1} MS1={ms[0]} MS2={ms[1]} KAPPA={kap} KAPR={kap} RCLK={rclk} MAS={mas}")
    L.append(' '.join(s.split()))
for sp in ('H', 'P'):
    for ch, ms in CH[sp].items():
        for n in (1, 2):
            for et, e in ES: job(f"A_{sp}_{ch}_n{n}_{et}", sp, ms, n, e, 1, 1, 1)
    for et, e in ES: job(f"A_{sp}_Z_n3_{et}", sp, (0, 0), 3, e, 1, 1, 1)
for sp in ('H', 'P'):
    for ch, ms in CH[sp].items():
        for n in (1, 2):
            for et, e in ES: job(f"B_{sp}_{ch}_n{n}_{et}", sp, ms, n, e, 1, 1, 0)
for sp in ('H', 'P'):
    for n in (1, 2):
        for et, e in ES: job(f"T_{sp}_Z_n{n}_{et}", sp, (0, 0), n, e, 1, 2, 1)
for k, kt in ((0.5, 'k05'), (2, 'k20')):
    for sp in ('H', 'P'):
        for n in (1, 2):
            for et, e in ES: job(f"E_{sp}_Z_n{n}_{et}_{kt}", sp, (0, 0), n, e, k, 1, 1)
print('\n'.join(L))
