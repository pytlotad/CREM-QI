# Audit 1226: o-Ps 1S - 2S fully from track 1116 + literature blocks (no runs):
# nu = 3/8 R_inf c (nonrelativistic, mu = m/2) + alpha^4 of track 1116 [(D2 - D1) 1207 + (B2 - B1) + (C2 - C1) 1215 / 1217]
#      + alpha^5 of 640 (Pineda-Soto (3.8): 1^3S1 - 2^3S1 -1501.44) - a_e in the contact (G1 = g_e in the runs; one loop already has c_F) [+ m alpha^6 1014, report].
import os, re
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(s): OUT.append(s); print(s)
def rd(f): return open(os.path.join(D, '..', f)).read()
t07, t15, t17 = rd('section-1207/out/ana1207.txt'), rd('section-1215/out/ana1215.txt'), rd('section-1217/out/ana1217.txt')
def g(t, rx): return float(re.search(rx, t).group(1))
dD = g(t07, r'oPs:.*?tor 1116 2S - 1S \+([0-9.]+) MHz')
B2, C2 = g(t15, r'B \(Darwin 2S\) ([-+0-9.]+)'), g(t15, r'C o-Ps ([-+0-9.]+)')
B1, C1 = g(t17, r'B \(Darwin\) ([-+0-9.]+)'), g(t17, r'C o-Ps ([-+0-9.]+)')
assert 'check 1^3S1-2^3S1 alpha^5: -1501.44 MHz' in rd('section-640/out/formula640.txt'); A5 = -1501.44
m6 = g(rd('section-1014/out/p1014_after.txt'), r'LINE 1S-2S_oPs ([0-9.]+)') - g(rd('section-1014/out/p1014_before.txt'), r'LINE 1S-2S_oPs ([0-9.]+)')
Rc = 10973731.568157 * 299792458 / 1e6        # CODATA 2022 R_inf c in MHz
a = 7.2973525693e-3; X = a ** 4 * 1.2355899662e20 / 1e6; G = (2.00231930436 / 2) ** 2
NR = 3 / 8 * Rc
# LO alpha^4 (Ferrell; units m alpha^4): S triplet E = -1/(2 n^3) + 11/(64 n^4) + 7/(12 n^3)
E = lambda n: -1 / (2 * n ** 3) + 11 / (64 * n ** 4) + 7 / (12 * n ** 3)
LO4 = (E(2) - E(1)) * X
ae = lambda n: (8 / n ** 3) / 96 * X * (G - 1)          # o-Ps contact (+1/4 X_c(n), X_c(2) = 4/96 X) times (g_e/2)^2 - 1
dae = ae(2) - ae(1)
T4 = dD + (B2 - B1) + (C2 - C1)
P(f'3/8 R_inf c (CODATA 2022) {NR:,.4f} MHz; X {X:.3f} MHz; (g_e/2)^2 {G:.9f}')
P(f'alpha^4 toru 1116: D2 - D1 {dD:+.3f} + B2 - B1 {B2 - B1:+.3f} + C2 - C1 {C2 - C1:+.3f} = {T4:+.3f} MHz; LO (g = 2) {LO4:+.3f}; a_e w kontakcie 2S - 1S {dae:+.3f}')
r = T4 - LO4 - dae
P(f'H1226l (alpha^4 toru = LO + a_e w 2 MHz): reszta {r:+.3f} MHz -> {"TAK" if abs(r) <= 2 else "NIE"}')
FEE, SF = 1233607216.4, 3.2; EV = 4.135667696e-9; ENG = 1233607220.9639
nu = NR + T4 + A5 - dae; nu6 = nu + m6
for lab, v in (('tor 1116 + alpha^5 (bez podwojnego a_e)', nu), ('to samo + m alpha^6 (1014)', nu6)):
    d = v - FEE
    P(f'  {lab}: {v:,.3f} MHz = {299792458e3 / v:.6f} nm = {v * EV:.8f} eV; Fee 1993 {FEE:,.1f}({SF}): {d:+.3f} MHz = {d * EV * 1e6:+.4f} ueV (z {d / SF:+.2f}, wzgl. {d / FEE:+.2e})')
P(f'  silnik (tabela 1223): {ENG - FEE:+.3f} MHz (z {(ENG - FEE) / SF:+.2f}); m alpha^6 1014 {m6:+.3f} MHz; poprzednio prototyp (1207, 963 + tor 1116 bez spinu) +579.774')
d = nu - FEE
P(f'H1226n (GLOWNA: |tor 1116 + alpha^5 - Fee| <= 15 MHz): {"TAK" if abs(d) <= 15 else "NIE"}')
P('kanaly: o-Ps (pomiar Fee 1993); p-Ps 1S - 2S bez pomiaru -- nie liczone')
open(os.path.join(D, 'out', 'ana1226.txt'), 'w').write('\n'.join(OUT) + '\n')
