# Audit 904 (L2 quasi-3D, spin vector, spin-orbit force): job list (name then env assignments; no trailing spaces).  Program ../local904.cpp
# (= local903 + D3 / SOF / TILT), MODE 0, RCLK 0 (L imported), KAPPA default (k 1), GAM 1e-3, C 137, e 0.6.
# P: D3 1 SOF 0 TILT 0 and D3 0, 6 channels, n 1, TEND 1e4.  Z: D3 1 SOF 1, no spin, n 1, 2.  S: one spin (MS2 1/2), TILT 30 / 60 / 90, n 1, 2.
# F: two spins TILT 60, n 1.  T: TILT 0 SOF 1, 6 channels, n 1.  TEND 3e4 except P.
PS = 'M1=1 G1=2.00231930436'
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
MS = {'Z': (0, 0), 'F0': (-0.5, 0.5), 'F1': (0.5, 0.5), 'pPs': (-0.5, 0.5), 'oPs': (0.5, 0.5), 'S1': (0, 0.5)}
CH = {'H': ('Z', 'F0', 'F1'), 'P': ('Z', 'pPs', 'oPs')}
L = []
def job(name, sp, ch, n, extra, tend=30000):
    w = 2.0 if sp == 'H' else 4.0; ms = MS[ch]
    s = (f"{name} {PS if sp == 'P' else ''} MODE=0 CLOCK=3 OMEGA=0 C=137 N0={n:.2f} E0=0.6 W={w} DX={w / 5:.4f} TEND={tend}"
         f" RR=0 GBAL=0 RCUT={0.05 if sp == 'H' else 0.1} MS1={ms[0]} MS2={ms[1]} KAPPA={-0.2e-6 / MU[sp]:.9e} {extra}")
    L.append(' '.join(s.split()))
for sp in ('H', 'P'):
    for ch in CH[sp]:
        job(f"P_{sp}_{ch}_n1_d0", sp, ch, 1, '', 10000); job(f"P_{sp}_{ch}_n1_d1", sp, ch, 1, 'D3=1 SOF=0 TILT=0', 10000)
for sp in ('H', 'P'):
    for n in (1, 2): job(f"Z_{sp}_Z_n{n}", sp, 'Z', n, 'D3=1 SOF=1 TILT=0')
for sp in ('H', 'P'):
    for n in (1, 2):
        for tl in (30, 60, 90): job(f"S_{sp}_S1_n{n}_t{tl}", sp, 'S1', n, f'D3=1 SOF=1 TILT={tl}')
for sp, chs in (('H', ('F0', 'F1')), ('P', ('pPs', 'oPs'))):
    for ch in chs: job(f"F_{sp}_{ch}_n1_t60", sp, ch, 1, 'D3=1 SOF=1 TILT=60')
for sp in ('H', 'P'):
    for ch in CH[sp]: job(f"T_{sp}_{ch}_n1_t0", sp, ch, 1, 'D3=1 SOF=1 TILT=0')
print('\n'.join(L))
