# Audit 1225: excess of the spinless base of track 1116 over LO (+8.746 MHz, 1215) split into A + B, contact and annihilation; LO convention
# (alpha^4 m c^2 with or without s^2 = (137/137.036)^2) decided by the annihilation part (no g-factor); contact vs LO x (g_e/2)^2 (runs used G1 = g_e).
# Consequence for 1224 V2: the alpha^5 S spin block of 640 (one loop, includes c_F = 1 + a_e) counts a_e in the contact twice.  No runs.
import os, re
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(s): OUT.append(s); print(s)
def rd(f): return open(os.path.join(D, '..', f)).read()
t15, t17, t24 = rd('section-1215/out/ana1215.txt'), rd('section-1217/out/ana1217.txt'), rd('section-1224/out/ana1224.txt')
def g(t, rx): return float(re.search(rx, t).group(1))
An, Bn, Co, Cp = -14602.129, g(t15, r'B \(Darwin 2S\) ([-+0-9.]+)'), g(t15, r'C o-Ps ([-+0-9.]+)'), g(t15, r'C p-Ps ([-+0-9.]+)')
assert 'baza A -14602.129' in t15
X1c, X1a = g(t17, r'kontakt X ([-+0-9.]+)'), g(t17, r'anihilacja ([-+0-9.]+) \(962')
a = 7.2973525693e-3; MC2H = 1.2355899662e20; X = a ** 4 * MC2H / 1e6; S2 = (137.0 / 137.035999177) ** 2; G = (2.00231930436 / 2) ** 2
P(f'X = alpha^4 m c^2 / h = {X:.3f} MHz; s^2 = {S2:.9f}; (g_e/2)^2 = {G:.9f} (G1 = g_e w biegach 1215 / 1217)')
# LO in units of X (1201): n = 2 triplet: contact +1/96, annihilation +3/96 (o-Ps), p-Ps contact -3/96; kin + darw + oo = -1/96.  n = 1: x 8.
res = {}
for name, fac in (('bez s^2', 1.0), ('z s^2', S2)):
    L = X * fac
    ann2 = Co + Cp / 3; con2 = -4 * Cp / 3   # o-Ps C = X_c/4 + A, p-Ps C = -3 X_c/4
    r = dict(ann1=X1a / (8 * 3 / 96 * L), ann2=ann2 / (3 / 96 * L), con1=X1c / (8 * 4 / 96 * L * G), con2=con2 / (4 / 96 * L * G), AB=(An + Bn) - (-1 / 96 * L))
    res[name] = r
    P(f'  LO {name}: anihilacja / LO n 1 {r["ann1"]:.6f}, n 2 {r["ann2"]:.6f}; kontakt / (LO (g_e/2)^2) n 1 {r["con1"]:.6f}, n 2 {r["con2"]:.6f}; A + B - LO {r["AB"]:+.3f} MHz')
s = res['bez s^2']; z = res['z s^2']
h1 = abs(s['ann1'] - 1) <= 3e-4 and abs(s['ann2'] - 1) <= 3e-4 and abs(z['ann1'] - 1) > abs(s['ann1'] - 1) and abs(z['ann2'] - 1) > abs(s['ann2'] - 1)
P(f'H1225s (konwencja LO bez s^2 -- anihilacja w 3e-4 przy n 1 i 2, z s^2 dalej): {"TAK" if h1 else "NIE"}')
h2 = abs(s['con1'] - 1) <= 3e-4 and abs(s['con2'] - 1) <= 3e-4
P(f'H1225g (kontakt = LO x (g_e/2)^2 w 3e-4 przy n 1 i 2): {"TAK" if h2 else "NIE"}')
ae = 1 / 96 * X * (G - 1); Clo = 4 / 96 * X; rest = (An + Bn + Co) - 3 / 96 * X - ae
P(f'  nadwyzka bazy nad LO {(An + Bn + Co) - 3 / 96 * X:+.3f} MHz = A + B {s["AB"]:+.3f} + C {Co - Clo:+.3f}; w C: a_e w kontakcie o-Ps (1/96 X ((g_e/2)^2 - 1)) {ae:+.3f}, reszta C {Co - Clo - ae:+.3f}')
h3 = abs(rest) <= 2
P(f'H1225d (GLOWNA: nadwyzka - a_e w kontakcie, |reszta| <= 2 MHz): {rest:+.3f} MHz -> {"TAK" if h3 else "NIE"}')
MEAS = [('nu0', 18501.02, 0.61, 'Gurung 2020'), ('nu1', 13012.42, 1.68, 'Hagena 1993'), ('nu2', 8627.94, 0.95, 'Sheldon 2023'), ('23S1-21P1', 11180.0, 6.40, 'Ley 1994')]
ENG = {'nu0': 18498.4108, 'nu1': 13012.5719, 'nu2': 8626.8737, '23S1-21P1': 11185.5368}
blk = t24[t24.index('== V2'):t24.index('H1224a')]
v2 = [float(x) for x in re.findall(r'^\s+\S+\s+([0-9.]+) MHz', blk, re.M)]; assert len(v2) == 4
ok = True; C = 299792.458; EV = 4.135667696e-3
P('== 1224 V2 bez podwojnego a_e (-%.3f MHz w kazdej linii; czesc a_e bloku S alpha^5 640 juz jest w biegach przez G1 = g_e) ==' % ae)
for (k, m, sg, ref), v in zip(MEAS, v2):
    x = v - ae; d = x - m; e = ENG[k] - m
    if k != '23S1-21P1': ok &= abs(d) <= 5
    P(f'  {k:10s} {x:.3f} MHz = {C / x:.4f} mm = {x * EV:.4f} ueV; pomiar {m} ({sg}) {ref}: {d:+.3f} MHz = {d * EV * 1e3:+.2f} neV (z {d / sg:+.2f}); silnik {e:+.3f} (z {e / sg:+.2f})')
P(f'H1225v (|reszta nu_J| <= 5 MHz): {"TAK" if ok else "NIE"}')
P('kanaly: o-Ps -- kontakt +1/4 i anihilacja (2^3S1; nu_J, singlet przez 2^3S1); p-Ps -- kontakt -3/4 (C p-Ps 1215, P1 1217); anihilacja tylko o-Ps')
open(os.path.join(D, 'out', 'ana1225.txt'), 'w').write('\n'.join(OUT) + '\n')
