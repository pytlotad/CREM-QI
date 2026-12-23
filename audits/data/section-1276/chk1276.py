# Audit 1276: "one clock for orbit and spin" as a source of the phase scale -- analytic closure for program 878 (no runs).
# Clock of local878 (CLOCK 3, MODE 0): dphi/dt = sum p.v - (MS1 Om1 + MS2 Om2), Om = Thomas-BMT rate (rad / time, no hbar).
# Idea tested: orbital phase scale kappa (dphi/dt = kappa sum p.v - sum MS Om) with spin unchanged -- does anything select kappa = 1?
# R1: code -- spin (MS1, MS2) enters only the clock, not the forces.  R2: the analytic spin term per orbit (MS Om T / 2pi on the circular
# orbit) reproduces the 'spin' column (J - J_phi) of the 880 circular runs (n 1, 2; H F0 / F1, p-Ps / o-Ps) to 2 %.
# R3: lock with kappa: kappa J - spin(J) = n; channel splitting / gross level at (kappa, C) equals the same at (1, C / kappa) to 1e-9,
# i.e. kappa is exactly degenerate with alpha -> fixed only by the measured alpha and Rydberg (hbar), not by the spin.
import os, re, math
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
SRC = open(os.path.join(D, '..', 'section-878', 'local878.cpp')).read().split('\n')
# ---- R1
uses = [(i + 1, l) for i, l in enumerate(SRC) if re.search(r'\bMS[12]\b', l)]
kinds = []
for n, l in uses:
    if 'envd("MS1"' in l: k = 'odczyt parametru'
    elif 'const bool spin' in l: k = 'flaga spin'
    elif 'd.dphi -= MS1 * d.om1 + MS2 * d.om2' in l: k = 'zegar (dphi)'
    elif 'printf' in l or l.strip().startswith('MODE, CLOCK'): k = 'wydruk naglowka'
    elif l.strip().startswith('//'): k = 'komentarz'
    else: k = 'INNE'
    kinds.append(k); P(f"  local878.cpp:{n}: {k}")
spinflag = [(i + 1, l) for i, l in enumerate(SRC) if re.search(r'\bspin\b', l) and 'const bool spin' not in l]
for n, l in spinflag:
    k = 'pola E, B do Thomasa-BMT (tylko om1, om2)' if 'if (spin)' in l else ('komentarz' if l.strip().startswith('//') else 'INNE')
    kinds.append(k); P(f"  local878.cpp:{n}: flaga spin -> {k}")
om_use = [(i + 1) for i, l in enumerate(SRC) if re.search(r'd\.om[12]|\bo[12]\b', l)]
P(f"  uzycia om1 / om2: linie {om_use} (zegar dphi, akumulatory Phi1 / Phi2, zerowanie)")
R1 = 'INNE' not in kinds
P(f"R1 (spin tylko w zegarze, nie w silach): {'TAK' if R1 else 'NIE'}")
# ---- R2: Thomas-BMT rate exactly as local878 (MODE 0, spin branch) on a circular orbit of action J
MH = 1836.15267343; GP, GE = 5.5856946893, 2.00231930436
SYS = {'H': dict(M1=MH, M2=1.0, G1=GP, G2=GE), 'Ps': dict(M1=1.0, M2=1.0, G1=GE, G2=GE)}
def spin_term(sp, J, MS1, MS2, C=137.0):
    s = SYS[sp]; M1, M2 = s['M1'], s['M2']; MT = M1 + M2; mu = M1 * M2 / MT
    R = J * J / mu; v = 1 / (mu * R) * J   # |v_rel| = L / (mu R) = 1 / J for L = J
    r = (R, 0.0); vr = (0.0, v); u1 = (-M2 / MT * vr[0], -M2 / MT * vr[1]); u2 = (M1 / MT * vr[0], M1 / MT * vr[1])
    crs = lambda a, b: a[0] * b[1] - a[1] * b[0]; r3 = R ** 3
    E1 = (r[0] / r3, r[1] / r3); E2 = E1
    B1 = (-1 / C) * crs(u2, (-r[0], -r[1])) / r3; B2 = (1 / C) * crs(u1, r) / r3
    def om(qq, m, g2, u, E, Bz):
        b2 = (u[0] ** 2 + u[1] ** 2) / C ** 2; ga = 1 / math.sqrt(1 - b2); bxE = (u[0] * E[1] - u[1] * E[0]) / C
        return -(qq / (m * C)) * ((g2 / 2 - 1 + 1 / ga) * Bz - (g2 / 2 - ga / (ga + 1)) * bxE)
    o1 = om(+1.0, M1, s['G1'], u1, E1, B1); o2 = om(-1.0, M2, s['G2'], u2, E2, B2); T = 2 * math.pi * J ** 3 / mu
    return (MS1 * o1 + MS2 * o2) * T / (2 * math.pi)
CH = {'F0': (-0.5, 0.5), 'F1': (0.5, 0.5), 'p-Ps': (-0.5, 0.5), 'o-Ps': (0.5, 0.5)}
MEAS = {('H', 'F0', 1): 1.331e-05, ('H', 'F1', 1): 1.339e-05, ('H', 'F0', 2): 3.328e-06, ('H', 'F1', 2): 3.348e-06,
        ('Ps', 'o-Ps', 1): 2.001e-05, ('Ps', 'p-Ps', 1): 0.0, ('Ps', 'o-Ps', 2): 5.003e-06, ('Ps', 'p-Ps', 2): 0.0}   # ana880.txt, U runs (e 0, C 137)
ok2 = True
for (sp, ch, n), m in MEAS.items():
    a = spin_term(sp, n, *CH[ch])
    if m == 0.0: g = abs(a) < 1e-12; P(f"  {sp:2s} {ch:4s} n {n}: analitycznie {a:+.4e}, bieg 880 {m:+.3e} -> {'T' if g else 'N'} (|a| < 1e-12)")
    else: g = abs(a / m - 1) <= 0.02; P(f"  {sp:2s} {ch:4s} n {n}: analitycznie {a:+.4e}, bieg 880 {m:+.3e} ({a / m - 1:+.4f}) -> {'T' if g else 'N'}")
    ok2 &= g
P(f"R2 (czlon spinu na obieg = kolumna spin 880 do 2 %, 8/8): {'TAK' if ok2 else 'NIE'}")
# ---- R3: lock kappa J - spin(J) = n (fixed point), splitting / gross level; degeneracy (kappa, C) <-> (1, C / kappa)
def lockJ(sp, n, ch, kap, C):
    J = n / kap
    for _ in range(50): J = (n + spin_term(sp, J, *CH[ch], C=C)) / kap
    return J
def ratio(sp, n, chA, chB, kap, C):
    mu = SYS[sp]['M1'] * SYS[sp]['M2'] / (SYS[sp]['M1'] + SYS[sp]['M2']); E = lambda J: -mu / (2 * J * J)
    JA, JB = lockJ(sp, n, chA, kap, C), lockJ(sp, n, chB, kap, C); return (E(JB) - E(JA)) / abs(E(JA)), JA, JB
ok3 = True
for sp, a, b in (('H', 'F0', 'F1'), ('Ps', 'p-Ps', 'o-Ps')):
    for n in (1, 2):
        r1 = ratio(sp, n, a, b, 1.0, 137.0)[0]
        for kap in (0.5, 0.9, 1.1, 2.0):
            rk, JA, JB = ratio(sp, n, a, b, kap, 137.0); rd = ratio(sp, n, a, b, 1.0, 137.0 / kap)[0]; dev = abs(rk / rd - 1); g = dev <= 1e-9; ok3 &= g
            P(f"  {sp:2s} n {n} kappa {kap:.1f}: J_{a} {JA:.8f} J_{b} {JB:.8f}; rozszczepienie / poziom {rk:+.6e} (kappa 1: {r1:+.6e}, x{rk / r1:.4f}, kappa^2 {kap * kap:.4f}); "
              f"przy (1, C / kappa) {rd:+.6e}, roznica wzgl. {dev:.1e} {'T' if g else 'N'}")
P(f"R3 (kappa nieodroznialne od C -> C / kappa, czyli od zmiany alfa, do 1e-9): {'TAK' if ok3 else 'NIE'}")
P('kanaly: wodor F = 0 (MS1 -1/2, MS2 +1/2) / F = 1 (+1/2, +1/2); pozytonium p-Ps / o-Ps osobno (p-Ps: czlony e+ i e- znosza sie dokladnie)')
open(os.path.join(D, 'out', 'chk1276.txt'), 'w').write('\n'.join(OUT) + '\n')
