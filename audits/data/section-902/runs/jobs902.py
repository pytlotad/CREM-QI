# Audit 902 (source of the capture energy step): job list (name then env assignments; no trailing spaces).  Program ../local902.cpp
# (= local901 + WDG), MODE 0, CHIP 1, RCLK 1, MAS 1, WDG 1, TEND 2e4.  KAPPA = kpsi x default, KAPR = q x default.  Settings as 901.
# D: q 3000 kpsi 1 (n 1, 2 x e 0.8 x 6 channels; n 1, 2 x e 0.3 x H Z, Ps Z).  Q: q 300.  P: kpsi 0.  N: q 0.  H: D n 1 e 0.8 Z at H 0.0025.
PS = 'M1=1 G1=2.00231930436'
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
CH = {'H': {'Z': (0, 0), 'F0': (-0.5, 0.5), 'F1': (0.5, 0.5)}, 'P': {'Z': (0, 0), 'pPs': (-0.5, 0.5), 'oPs': (0.5, 0.5)}}
L = []
def job(name, sp, ms, n, e, kpsi, q, extra=''):
    w = 2.0 if sp == 'H' else 4.0; kd = -0.2 * 1e-6 / MU[sp]
    s = (f"{name} {PS if sp == 'P' else ''} MODE=0 CLOCK=3 OMEGA=0 C=137 N0={n:.2f} E0={e} W={w} DX={w / 5:.4f} TEND=20000"
         f" RR=0 GBAL=0 RCUT={0.05 if sp == 'H' else 0.1} MS1={ms[0]} MS2={ms[1]} KAPPA={kpsi * kd:.9e} KAPR={q * kd:.9e} RCLK=1 MAS=1 CHIP=1 WDG=1 {extra}")
    L.append(' '.join(s.split()))
for sp in ('H', 'P'):
    for ch, ms in CH[sp].items():
        for n in (1, 2): job(f"D_{sp}_{ch}_n{n}_e8", sp, ms, n, 0.8, 1, 3000)
    for n in (1, 2): job(f"D_{sp}_Z_n{n}_e3", sp, (0, 0), n, 0.3, 1, 3000)
for arm, kpsi, q in (('Q', 1, 300), ('P', 0, 3000), ('N', 1, 0)):
    for sp in ('H', 'P'):
        for n in (1, 2): job(f"{arm}_{sp}_Z_n{n}_e8", sp, (0, 0), n, 0.8, kpsi, q)
for sp in ('H', 'P'): job(f"H_{sp}_Z_n1_e8", sp, (0, 0), 1, 0.8, 1, 3000, 'H=0.0025')
print('\n'.join(L))
