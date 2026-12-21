# Audit 1202: is the A error of 1201 (S - P without spin, +2 457 MHz with B) the known relativity deficit of the Ps S state on L = 1/2?
# Level D intercepts R0 (Ha, C = 137, k -> 0) of the 965 series against Sommerfeld(mu) + Barker-Glover recoil at the same (n, L).  No runs.
import os, re, mpmath as mp
H0 = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
mp.mp.dps = 30; C = mp.mpf(137); MU = mp.mpf(1) / 2; M = mp.mpf(2); n = 2
HA = 6.579683920502e9; S2 = (137.0 / 137.035999177) ** 2
t = open(os.path.join(H0, '..', 'section-965', 'out', 'ana965.txt')).read()
def R0(lab): return mp.mpf(re.search(re.escape(lab) + r'\s*: E0 [-+0-9.e]+ R0 ([-+0-9.e]+)', t).group(1))
def somm(L):   # Sommerfeld level with reduced mass, minus Bohr, in Ha (C = 137): mu c^2 [ (1 + a^2 / (n - L + sqrt(L^2 - a^2))^2)^(-1/2) - 1 ] + mu / (2 n^2)
    a = 1 / C; return MU * C**2 * ((1 + a**2 / (n - L + mp.sqrt(L**2 - a**2))**2) ** mp.mpf(-0.5) - 1) + MU / (2 * n**2)
BG = -MU**2 / (8 * M * n**4) / C**2 * 1   # Barker-Glover recoil -mu^2 alpha^2 / (8 M n^4) Ha (L-independent), as 1074 / 1169
TS, TP = somm(mp.mpf(1) / 2) + BG, somm(mp.mpf(3) / 2) + BG
P(f'cel S (2, 1/2) {float(TS):+.9e} Ha, cel P (2, 3/2) {float(TP):+.9e} Ha (Sommerfeld(mu) {float(somm(mp.mpf(1)/2)):+.6e} / {float(somm(mp.mpf(3)/2)):+.6e}, BG {float(BG):+.4e} = {float(BG) * HA * S2:+.3f} MHz)')
P('== H1202s: stan S (2, 1/2) Ps, R0 / cel, cztery serie ==')
ss = {}
for lab in ('S 962 N', 'S 946 D', 'S 923', 'S 955 P0'): r = R0(lab); ss[lab] = float(r / TS); P(f'  {lab:9s}: R0 {float(r):+.9e} Ha, R0 / cel {ss[lab]:.4f}, R0 - cel {float((r - TS)) * HA * S2:+.3f} MHz')
hs = all(0.80 <= v <= 0.92 for v in ss.values()); P(f'H1202s: {"TAK" if hs else "NIE"}')
P('== H1202p: stan P (2, 3/2) Ps (964 Z) ==')
rp = R0('Z 964'); qp = float(rp / TP); P(f'  Z 964: R0 {float(rp):+.9e} Ha, R0 / cel {qp:.4f}, R0 - cel {float(rp - TP) * HA * S2:+.3f} MHz')
hp = abs(qp - 1) <= 0.01; P(f'H1202p: {"TAK" if hp else "NIE"}')
P('== H1202g (GLOWNA): niedobor stanu S wyjasnia >= 90 % bledu A + B z 1201 (+2 456,707 MHz) ==')
dS = float(R0('S 962 N') - TS) * HA * S2; dP = float(rp - TP) * HA * S2; A = float(R0('S 962 N') - rp) * HA * S2; Acel = float(TS - TP) * HA * S2
P(f'  A prototyp {A:+.3f} MHz, A z celu (Sommerfeld S - P, BG sie znosi) {Acel:+.3f} MHz, A / cel {A / Acel:.4f}; blad A {A - Acel:+.3f} = S {dS:+.3f} - P {dP:+.3f} MHz')
share = dS / 2456.707; hg = share >= 0.9
P(f'  udzial stanu S w bledzie A + B: {share:.4f}; reszta (B wobec Darwin + kontakt orbit-orbit, P) {2456.707 - dS:+.3f} MHz')
P(f'H1202g: {"TAK" if hg else "NIE"}')
open(os.path.join(H0, 'out', 'ana1202.txt'), 'w').write('\n'.join(OUT) + '\n')
