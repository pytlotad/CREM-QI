# Audit 1231: Ps lines of 1224-1228 recomputed at LO level (no runs).  Shift runs (B, O, P) of 1215 / 1217: S_lin = (S - b_pred S_LO^2) / (1 + a_n),
# b_pred = -(3/2) n^2 / (HA mu), a_n = mean of B and O runs (1229; 1/C^2 relativistic, 1230).  Spinless D / A: the alpha^6 part of the Sommerfeld(mu) + BG
# targets removed (target - Ferrell LO), the run's deviation from its target kept.  Then + QED imports as 1224-1228; m alpha^6 of 1014 as a flagged report.
import os, re, math
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(s): OUT.append(s); print(s)
def rd(s, f): return open(os.path.join(D, '..', f'section-{s}', 'out', f)).read()
t15, t17, t07, t05, t14, t22 = rd('1215', 'ana1215.txt'), rd('1217', 'ana1217.txt'), rd('1207', 'ana1207.txt'), rd('1205', 'ana1205.txt'), rd('1214', 'ana1214.txt'), rd('1222', 'ana1222.txt')
def g(t, rx): return float(re.search(rx, t).group(1))
def run(t, nm): return g(t, rf'  {nm}: END.*?E - E\([A-Za-z0-9_]+\) ([-+0-9.]+) MHz')
R = {1: {k: run(t17, k) for k in ('B1_k4', 'O1_k4', 'O1_k8', 'P1_k4')}, 2: {k: run(t15, k) for k in ('B_k2', 'O_k2', 'O_k4', 'Pp_k2')}}
a_ = 7.2973525693e-3; X = a_ ** 4 * 1.2355899662e20 / 1e6; G = (2.00231930436 / 2) ** 2; HA = 6.579683920502e9 * (137 / 137.035999177) ** 2; mu = 0.5
EV = 4.135667696e-3
lin = {}
for n in (1, 2):
    f = 8 / n ** 3; Bl, Xc, Al = 3 / 96 * X * f, 4 / 96 * X * f * G, 3 / 96 * X * f; tgt = {'B': Bl, 'O': Bl + Xc / 4 + Al, 'P': Bl - 3 * Xc / 4}; bp = -1.5 * n ** 2 / (HA * mu)
    av = [(S - tgt[k[0]] - bp * tgt[k[0]] ** 2) / tgt[k[0]] for k, S in R[n].items() if k[0] in 'BO']; an = sum(av) / len(av)
    L = {k[0]: (S - bp * tgt[k[0]] ** 2) / (1 + an) for k, S in R[n].items() if k in ('B1_k4', 'O1_k4', 'P1_k4', 'B_k2', 'O_k2', 'Pp_k2')}
    lin[n] = dict(B=L['B'], Co=L['O'] - L['B'], Cp=L['P'] - L['B'], a=an, Bl=Bl, Col=Xc / 4 + Al, Cpl=-3 * Xc / 4)
    P(f'n {n}: a {an:.4e}; B {L["B"]:.3f} (LO {Bl:.3f}, {L["B"] / Bl - 1:+.1e}); C o-Ps {lin[n]["Co"]:.3f} (LO z g_e {Xc / 4 + Al:.3f}, {lin[n]["Co"] / (Xc / 4 + Al) - 1:+.1e}); '
      f'C p-Ps {lin[n]["Cp"]:.3f} (LO z g_e {-3 * Xc / 4:.3f}, {lin[n]["Cp"] / (-3 * Xc / 4) - 1:+.1e})')
hl = all(abs(lin[n][k] / lin[n][k + 'l'] - 1) <= 3e-5 for n in (1, 2) for k in ('B', 'Co', 'Cp'))
P(f'H1231l (B, C o-Ps, C p-Ps po korekcie w 3e-5 od LO z g_e, n 1 i 2): {"TAK" if hl else "NIE"}')
# spinless parts
A, TA = g(t05, r'A tor 1116 ([-+0-9.]+) MHz'), g(t05, r'wobec celu ([-+0-9.]+)'); ALO = -4 / 96 * X; A1 = A - (TA - ALO)
D1, T1 = g(t07, r'pozne ([-+0-9.]+) MHz \(Q'), g(t07, r'1S ([-+0-9.]+) MHz, 2S'); D2, T2 = g(t07, r'D ([-+0-9.]+) MHz \(ana1204'), g(t07, r'2S ([-+0-9.]+) MHz\n')
E = lambda n: -1 / (2 * n ** 3) + 11 / (64 * n ** 4) + 7 / (12 * n ** 3); LO4 = (E(2) - E(1)) * X
dDLO = LO4 - (lin[2]['Bl'] - lin[1]['Bl']) - ((4 / 96 * X) - (32 / 96 * X))   # Ferrell 1S-2S minus B and C(o) at g = 2
dD1 = (D2 - D1) - ((T2 - T1) - dDLO)
P(f'A {A:.3f}, cel {TA:.3f} (alpha^6 celu {TA - ALO:+.3f}), A_LO {ALO:.3f}: A bez alpha^6 {A1:.3f} ({A1 - ALO:+.3f})')
P(f'D2 - D1 {D2 - D1:.3f}, cel {T2 - T1:.3f} (alpha^6 celu {(T2 - T1) - dDLO:+.3f}), LO {dDLO:.3f}: bez alpha^6 {dD1:.3f} ({dD1 - dDLO:+.3f})')
# lines
ae2, ae1 = 4 / 96 * X * (G - 1) / 4 * 1, 32 / 96 * X * (G - 1) / 4   # a_e in the o-Ps contact (+1/4 X_c)
V2 = 357.39 + 2.91 - 125.6871
aP, tP = g(t22, r'a_P = SO x 9/8 / 1,5 = ([0-9.]+)'), g(t22, r't_P = -T0 = ([0-9.]+)')
c1 = A1 + lin[2]['B'] + lin[2]['Co']
M6 = {k: g(rd('1014', 'p1014_after.txt'), rf'LINE {re.escape(k)} ([0-9.]+)') - g(rd('1014', 'p1014_before.txt'), rf'LINE {re.escape(k)} ([0-9.]+)') for k in ('nu0', 'nu1', 'nu2', '2^3S1-2^1P1', '1S-2S_oPs')}
RAW = {'nu0': -3.883, 'nu1': -1.337, 'nu2': -2.506, '2^3S1-2^1P1': 4.173, '1S-2S_oPs': 11.413}
MEAS = {'nu0': (18501.02, 0.61, 'Gurung 2020'), 'nu1': (13012.42, 1.68, 'Hagena 1993'), 'nu2': (8627.94, 0.95, 'Sheldon 2023'), '2^3S1-2^1P1': (11180.0, 6.40, 'Ley 1994'),
        '1S-2S_oPs': (1233607216.4, 3.2, 'Fee 1993')}
X_J = {0: -2, 1: -1, 2: 1}; T_J = {0: -4.0, 1: 2.0, 2: -0.4}
VAL = {f'nu{J}': c1 - (aP * X_J[J] + tP * T_J[J]) + V2 - ae2 for J in (0, 1, 2)}; VAL['2^3S1-2^1P1'] = c1 + V2 - ae2
NR = 3 / 8 * 10973731.568157 * 299792458 / 1e6
a4 = dD1 + (lin[2]['B'] - lin[1]['B']) + (lin[2]['Co'] - lin[1]['Co'])
VAL['1S-2S_oPs'] = NR + a4 - 1501.44 - (ae2 - ae1)
P(f'baza c (bez alpha^6) {c1:.3f} MHz (1222-1225: 10958.030); alpha^4 1S-2S toru {a4:.3f} wobec LO + a_e {LO4 + ae2 - ae1:.3f} ({a4 - LO4 - ae2 + ae1:+.3f})')
ok = True
for k, v in VAL.items():
    m, s, ref = MEAS[k]; d = v - m; d6 = d + M6[k]
    lim = 10 if k.startswith('nu') else (15 if k.startswith('2^3') else 25)
    if k != '2^3S1-2^1P1': ok &= abs(d) <= lim
    unit = f'{299792.458 / v:.4f} mm = {v * EV:.4f} ueV' if v < 1e6 else f'{299792458e3 / v:.6f} nm = {v * EV * 1e-6:.8f} eV'
    P(f'  {k:12s} {v:,.3f} MHz = {unit}; {ref}: {d:+.3f} MHz (z {d / s:+.2f}); raport + m alpha^6 1014 ({M6[k]:+.3f}): {d6:+.3f} (z {d6 / s:+.2f}); w 1225 / 1226 {RAW[k]:+.3f}')
# HFS and lifetimes
L1 = -(a_ / math.pi) * (8 / 9 + math.log(2) / 2) * X; H1 = (lin[1]['Co'] - lin[1]['Cp']) + L1 - 4 / 7 * 7 / 12 * X * (G - 1)
d = H1 - 203389.1; ok &= abs(d) <= 15
P(f'  HFS 1S     {H1:,.3f} MHz = {299792.458 / H1:.4f} mm = {H1 * EV:.4f} ueV; Ritter 1984: {d:+.3f} MHz (z {d / 0.74:+.1f}); + alpha^6 ln (+19,125): {d + 19.125:+.3f}; w 1228 +12.542')
rho = (lin[1]['Co'] + lin[1]['Cp'] / 3) / (3 / 96 * X * 8)
for nm, te, m, s, un in (('p-Ps', 125.161446, 1e6 / 7990.9, 1e6 * 1.7 / 7990.9 ** 2, 'ps'), ('o-Ps', 142.045709, 1e3 / 7.0404, 1e3 * math.hypot(.001, .0008) / 7.0404 ** 2, 'ns')):
    t = te / rho; d = t - m; ok &= abs(d / s) <= 2
    P(f'  tau {nm}   {t:.6f} {un} (rho {rho:.6f}); pomiar {m:.6f}({s:.6f}): {d:+.6f} (z {d / s:+.2f}); w 1227 rho 1.000029')
P(f'H1231p (GLOWNA: nu_J <= 10 MHz, 1S-2S <= 25 MHz, HFS 1S <= 15 MHz, tau |z| <= 2; bez m alpha^6): {"TAK" if ok else "NIE"}')
P('uwaga: czesc spinowa P (a_P, t_P z biegow na orbicie (2, 3/2), 1214) bez korekty skali -- skala orbity P nieznana (~1e-4 x 2742 MHz ~ 0,5 MHz)')
P('kanaly: o-Ps (nu_J, 1S-2S, tau o-Ps), p-Ps (tau p-Ps), oba (singlet 2^3S1-2^1P1, HFS)')
open(os.path.join(D, 'out', 'ana1231.txt'), 'w').write('\n'.join(OUT) + '\n')
