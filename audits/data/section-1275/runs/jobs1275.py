# Audit 1275: basin of n = 1 from below in the local-field prototype (local878.cpp unchanged, as 880 / 1273: CLOCK 3 S3, OMEGA 0, MODE 0, C 137,
# W 2 H / 4 Ps, DX W/5).  Step H 0.005 as 1273: the engine itself uses he = H min(1, r^1.5), i.e. 1257 (H) / 889 (Ps) steps per circular orbit
# for r < 1.  (Prereg version: H = min(0.005, T0/400) -- reduced the step twice; withdrawn in UZUPELNIENIE 1 before any short run finished.)
# L (long): N0 0.95, TEND 6e5, 4 channels.  G (sign, TEND 3e4): N0 0.30 / 0.50 / 0.80 / 0.90, 4 channels.
# K (control, KAPPA 0 = no guidance force, numerical drift floor of J_phi): N0 0.30 / 0.50, H F0 and Ps p-Ps.
import math
MH = 1836.15267343; PS = 'M1=1 G1=2.00231930436'
CH = {'F0': 'MS1=-0.5 MS2=0.5', 'F1': 'MS1=0.5 MS2=0.5', 'pPs': 'MS1=-0.5 MS2=0.5', 'oPs': 'MS1=0.5 MS2=0.5'}
L = []
def job(name, sp, N0, ch, tend, extra=''):
    w = 2.0 if sp == 'H' else 4.0; h = 0.005
    L.append(' '.join(f"{name} {PS if sp == 'P' else ''} CLOCK=3 OMEGA=0 C=137 N0={N0:.2f} E0=0 W={w} DX={w / 5:.4f} H={h:.6g} TEND={tend} {CH[ch]} {extra}".split()))
for ch in ('F0', 'F1'): job(f"L95_H_{ch}", 'H', 0.95, ch, 600000)
for ch in ('pPs', 'oPs'): job(f"L95_P_{ch}", 'P', 0.95, ch, 600000)
for N0 in (0.30, 0.50, 0.80, 0.90):
    for ch in ('F0', 'F1'): job(f"G{int(round(N0 * 100)):02d}_H_{ch}", 'H', N0, ch, 30000)
    for ch in ('pPs', 'oPs'): job(f"G{int(round(N0 * 100)):02d}_P_{ch}", 'P', N0, ch, 30000)
for N0 in (0.30, 0.50):
    job(f"K{int(round(N0 * 100)):02d}_H_F0", 'H', N0, 'F0', 30000, 'KAPPA=0'); job(f"K{int(round(N0 * 100)):02d}_P_pPs", 'P', N0, 'pPs', 30000, 'KAPPA=0')
print('\n'.join(L))
