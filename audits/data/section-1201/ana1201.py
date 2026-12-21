# Audit 1201: where nu0 / nu1 / nu2 of o-Ps n = 2 in L6 (965) go wrong -- prototype components (from the series printed in ana965.txt)
# against the leading-order (alpha^4) Breit-Pauli decomposition for Ps; totals against measurements.  No runs.
import os, re, mpmath as mp
H0 = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
mp.mp.dps = 30; a = 1 / mp.mpf('137.035999177'); MC2H = mp.mpf('1.23558996381e20')  # m_e c^2 / h in Hz (CODATA 2018)
X = float(a**4 * MC2H / 1e6)  # alpha^4 m c^2 / h in MHz
HA = 6.579683920502e9; S2 = (137.0 / 137.035999177) ** 2   # as ana955 / 965 (C = 137 levels rescaled)
t = open(os.path.join(H0, '..', 'section-965', 'out', 'ana965.txt')).read()
def ser(lab):
    m = re.search(re.escape(lab) + r'\s*: E0 ([-+0-9.e]+) R0 ([-+0-9.e]+)', t); return float(m.group(1)), float(m.group(2))
SN, SD, S0, SP0, Z = ser('S 962 N'), ser('S 946 D'), ser('S 923'), ser('S 955 P0'), ser('Z 964')
A = S2 * HA * (SN[1] - Z[1]); B = S2 * HA * (SD[0] - S0[0]); C = S2 * HA * (SN[0] - SP0[0]); base = A + B + C
SP = {J: float(re.search(rf'nu{J} \(TILT \d+\): spin ([-+0-9.]+) MHz', t).group(1)) for J in (0, 1, 2)}
NU = {J: float(re.search(rf'nu{J} \(TILT \d+\): spin [-+0-9.]+ MHz \| nu{J} ([-+0-9.]+) MHz', t).group(1)) for J in (0, 1, 2)}
MEAS = {0: (18501.02, 0.61, 'Gurung et al., PRL 125, 073002 (2020)'), 1: (13012.42, 1.68, 'Hagena et al., PRL 71, 2887 (1993)'), 2: (8627.94, 0.95, 'Sheldon et al., PRL 131, 043001 (2023)')}
# LO theory, units of X = alpha^4 m c^2 (Berestetskii, Lifshitz, Pitaevskii, QED par. 84; Ferrell, Phys. Rev. 84, 858 (1951)), n = 2:
# 2^3S1 - 2P(spin-independent): kinetic -1/96, Darwin +1.5/96, orbit-orbit -1.5/96, Fermi contact (triplet, +1/4 of 1/(3 n^3)) +1/96, annihilation +3/96;
# 2^3P_J spin part a <L.S> + b <S12>, a = 0.75/96, b = 0.125/96, <L.S> = 1, -1, -2 and <S12> = -2/5, 2, -4 for J = 2, 1, 0.
T = {'kin': -1 / 96, 'darw': 1.5 / 96, 'oo': -1.5 / 96, 'cont': 1 / 96, 'ann': 3 / 96}; LS = {2: 1, 1: -1, 0: -2}; S12 = {2: -0.4, 1: 2, 0: -4}
ta, tb = 0.75 / 96 * X, 0.125 / 96 * X; TSP = {J: ta * LS[J] + tb * S12[J] for J in (0, 1, 2)}; tbase = sum(T.values()) * X
P(f'alpha^4 m c^2 / h = {X:.3f} MHz; skala C = 137 -> 137,036: s^2 = {S2:.9f}')
P('== D1: skladniki prototypu (965) sumuja sie do nu_J z ana965 ==')
d1 = all(abs(base - SP[J] - NU[J]) < 0.01 for J in (0, 1, 2))
P(f'  baza {base:+.3f} = A (S - P orbitalnie, bez faz) {A:+.3f} + B (Darwin 2S, DARW) {B:+.3f} + C (kontakt + anihilacja 2S) {C:+.3f} MHz')
for J in (2, 1, 0): P(f'  nu{J}: baza - spin {SP[J]:+.3f} = {base - SP[J]:+.3f} wobec ana965 {NU[J]:+.3f} MHz')
P(f'H1201s: {"TAK" if d1 else "NIE"}')
P('== D2: teoria LO wobec pomiaru (czy LO nadaje sie na rozklad; roznica = QED wyzszych rzedow) ==')
LO = {J: tbase - TSP[J] for J in (0, 1, 2)}; d2 = True
for J in (2, 1, 0):
    m, s, c = MEAS[J]; d2 &= abs(LO[J] / m - 1) <= 0.03
    P(f'  nu{J}: LO {LO[J]:.3f} MHz = {299792458e3 / LO[J]:.3f} mm = {LO[J] * 4.135667696e-3:.4f} ueV wobec {m}({s}) {c}: pomiar - LO {m - LO[J]:+.3f} MHz ({m / LO[J] - 1:+.4f})')
P(f'H1201l: {"TAK" if d2 else "NIE"}')
P('== D3: skladniki: prototyp wobec LO (MHz) ==')
P(f'  A + B (S - P bez spinu: kinetyka + Darwin + orbit-orbit) prototyp {A + B:+.3f}, LO {(T["kin"] + T["darw"] + T["oo"]) * X:+.3f}, roznica {A + B - (T["kin"] + T["darw"] + T["oo"]) * X:+.3f}')
P(f'     w tym: A prototyp {A:+.3f} wobec LO kinetyka + orbit-orbit bez czesci kontaktowej -- rozdzial A / B w LO zalezy od tego, ile orbit-orbit DARW niesie (946: "Darwin + kontakt orbit-orbit")')
P(f'     B prototyp {B:+.3f} wobec LO Darwin {T["darw"] * X:+.3f} ({B / (T["darw"] * X):.4f} x)')
P(f'  C (kontakt + anihilacja 2S) prototyp {C:+.3f}, LO {(T["cont"] + T["ann"]) * X:+.3f}, roznica {C - (T["cont"] + T["ann"]) * X:+.3f} ({C / ((T["cont"] + T["ann"]) * X):.5f} x)')
P(f'  baza prototyp {base:+.3f}, LO {tbase:+.3f}, roznica {base - tbase:+.3f}')
pa = (SP[2] - SP[1]) / 2 + 0; M = [[1, -0.4], [-1, 2]]; det = M[0][0] * M[1][1] - M[0][1] * M[1][0]
pa = (SP[2] * M[1][1] - M[0][1] * SP[1]) / det; pb = (M[0][0] * SP[1] - M[1][0] * SP[2]) / det
P(f'  spin 2^3P_J: dopasowanie prototypu do a <L.S> + b <S12> z J = 2, 1: a {pa:+.3f} (LO {ta:+.3f}, {pa / ta:.4f} x), b {pb:+.3f} (LO {tb:+.3f}, {pb / tb:.4f} x); J = 0 z dopasowania {-2 * pa - 4 * pb:+.3f} wobec {SP[0]:+.3f}')
for J in (2, 1, 0): P(f'  spin P{J}: prototyp {SP[J]:+.3f}, LO {TSP[J]:+.3f}, roznica {SP[J] - TSP[J]:+.3f} MHz')
P('== D4: budzet bledu nu_J (prototyp - pomiar) = baza - spin - QED wyzszych rzedow ==')
big = {}
for J in (2, 1, 0):
    m = MEAS[J][0]; eb, es, eq = base - tbase, -(SP[J] - TSP[J]), -(m - LO[J]); tot = NU[J] - m
    P(f'  nu{J}: {tot:+.3f} MHz = baza {eb:+.3f} + spin {es:+.3f} + (LO - pomiar) {eq:+.3f}  [suma {eb + es + eq:+.3f}]'); big[J] = max((abs(eb), 'baza'), (abs(es), 'spin'))[1]
P(f'  najwiekszy skladnik: nu2 {big[2]}, nu1 {big[1]}, nu0 {big[0]}')
g = big[2] == 'baza' and big[1] == 'baza'
P(f'H1201g (GLOWNA: w nu1 i nu2 najwiekszy blad to baza S - P, nie spin): {"TAK" if g else "NIE"}')
open(os.path.join(H0, 'out', 'ana1201.txt'), 'w').write('\n'.join(OUT) + '\n')
