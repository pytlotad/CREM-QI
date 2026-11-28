# Audit 878: job list (name then env assignments; no trailing spaces).  MODE 0 throughout.
import math
MH = 1836.15267343; PS = 'M1=1 G1=2.00231930436'
def mu(sp): m1 = 1 if sp == 'P' else MH; return m1 / (m1 + 1)
def T(sp, n): return 2 * math.pi * n ** 3 / mu(sp)
def E(sp, n): return -mu(sp) / (2 * n * n)
SP = lambda sp: PS + ' ' if sp == 'P' else ''
L = []
CH = {'F0': 'MS1=-0.5 MS2=0.5', 'F1': 'MS1=0.5 MS2=0.5', 'pPs': 'MS1=-0.5 MS2=0.5', 'oPs': 'MS1=0.5 MS2=0.5', '': ''}
# E: equivalence pairs (N0 = n exactly -- disclosed change, UZUPELNIENIE 1)
for sp, n, ch in (('H', 1, ''), ('H', 2, ''), ('P', 1, ''), ('P', 2, ''), ('H', 1, 'F0'), ('H', 1, 'F1'), ('P', 1, 'pPs'), ('P', 1, 'oPs')):
    tag = f"{sp}{n}{'_' + ch if ch else ''}"
    for k, cl in (('A', 'CLOCK=3 OMEGA=0'), ('B', 'CLOCK=1 OMEGA=1')):
        L.append(f"E{k}_{tag} E0=0 {SP(sp)}N0={n} TEND=20000 {cl} {CH[ch]}".strip())
# B / Z: scripted jumps
TJ = 3000
def jump(name, sp, hi, lo, w, ch='', z=False):
    tb = 2 * math.pi / abs(E(sp, hi) - E(sp, lo)); tend = TJ + max(3000, 26 * tb); dx = 0.05 if w == 0.25 else 0.1
    cl = 'CLOCK=3 OMEGA=0' if z else 'CLOCK=1 OMEGA=1'
    L.append(f"{name} E0=0 KAPPA=0 {cl} {SP(sp)}N0={hi} W={w} DX={dx} TJ={TJ} NJ={lo} TEND={tend:.0f} DIP=1 DIPT0={TJ} DIPP=1e9 "
             f"DIPW={(tend - TJ) / T(sp, hi) + 1:.3f} DIPDT={T(sp, lo) / 32:.6f} {CH[ch]}".strip())
for w in (0.25, 1.0): jump(f"B_H21_w{w}", 'H', 2, 1, w)
for ch in ('F0', 'F1'): jump(f"B_H21_w1.5_{ch}", 'H', 2, 1, 1.5, ch)
for w in (0.25, 1.0, 1.5): jump(f"B_H32_w{w}", 'H', 3, 2, w)
jump("B_H31_w1.5", 'H', 3, 1, 1.5)
jump("B_P21_w0.25", 'P', 2, 1, 0.25)
for ch in ('pPs', 'oPs'): jump(f"B_P21_w1.5_{ch}", 'P', 2, 1, 1.5, ch)
jump("B_P21_w2.0", 'P', 2, 1, 2.0)
for w in (0.25, 2.0): jump(f"B_P32_w{w}", 'P', 3, 2, w)
jump("B_P31_w1.5", 'P', 3, 1, 1.5)
jump("Z_H21_w1.5_F0", 'H', 2, 1, 1.5, 'F0', True); jump("Z_P21_w1.5_pPs", 'P', 2, 1, 1.5, 'pPs', True)
print('\n'.join(L))
