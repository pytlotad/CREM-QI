# Audit 898 (L1, KAPR scan): job list (name then env assignments; no trailing spaces).  Program ../section-897/local897.cpp unchanged, MODE 0.
# A: RCLK 1 MAS 1 q 3000 (n 1, 2 x 4 e x 6 channels; n 3 x 4 e x H Z, Ps Z).  Q: q 300 / 30000 (n 1, 2 x 4 e x H Z, Ps Z).
# T: RCLK 2 MAS 1 q -3000.  C: q 3000, e 0.1.  E: q 3000, k 0.5 / 2 (n 1, 2 x e 0.3, 0.9 x H Z, Ps Z).  KAPR = q x KAPPA, KAPPA = k x default.
PS = 'M1=1 G1=2.00231930436'
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
CH = {'H': {'Z': (0, 0), 'F0': (-0.5, 0.5), 'F1': (0.5, 0.5)}, 'P': {'Z': (0, 0), 'pPs': (-0.5, 0.5), 'oPs': (0.5, 0.5)}}
ES = (('e3', 0.3), ('e6', 0.6), ('e8', 0.8), ('e9', 0.9))
L = []
def job(name, sp, ms, n, e, k, q, rclk):
    w = 2.0 if sp == 'H' else 4.0; kd = -0.2 * k * 1e-6 / MU[sp]
    s = (f"{name} {PS if sp == 'P' else ''} MODE=0 CLOCK=3 OMEGA=0 C=137 N0={n:.2f} E0={e} W={w} DX={w / 5:.4f} TEND=60000"
         f" RR=0 GBAL=0 RCUT={0.05 if sp == 'H' else 0.1} MS1={ms[0]} MS2={ms[1]} KAPPA={kd:.9e} KAPR={q * kd:.9e} RCLK={rclk} MAS=1")
    L.append(' '.join(s.split()))
for sp in ('H', 'P'):
    for ch, ms in CH[sp].items():
        for n in (1, 2):
            for et, e in ES: job(f"A_{sp}_{ch}_n{n}_{et}", sp, ms, n, e, 1, 3000, 1)
    for et, e in ES: job(f"A_{sp}_Z_n3_{et}", sp, (0, 0), 3, e, 1, 3000, 1)
for q in (300, 30000):
    for sp in ('H', 'P'):
        for n in (1, 2):
            for et, e in ES: job(f"Q_{sp}_Z_n{n}_{et}_q{q}", sp, (0, 0), n, e, 1, q, 1)
for sp in ('H', 'P'):
    for n in (1, 2):
        for et, e in ES: job(f"T_{sp}_Z_n{n}_{et}", sp, (0, 0), n, e, 1, -3000, 2)
for sp in ('H', 'P'):
    for n in (1, 2): job(f"C_{sp}_Z_n{n}_e1", sp, (0, 0), n, 0.1, 1, 3000, 1)
for k, kt in ((0.5, 'k05'), (2, 'k20')):
    for sp in ('H', 'P'):
        for n in (1, 2):
            for et, e in (('e3', 0.3), ('e9', 0.9)): job(f"E_{sp}_Z_n{n}_{et}_{kt}", sp, (0, 0), n, e, k, 3000, 1)
print('\n'.join(L))
