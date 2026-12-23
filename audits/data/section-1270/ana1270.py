# Audit 1270: HFS 1S (o-Ps - p-Ps) of track 1116 in variant A of 1266: 1231 value (LO from track + one loop, measured g in the contact)
# + the spin-dependent m alpha^6 part of Czarnecki, Melnikov, Yelkhovsky PRA 59, 4316 (1999) eq. (93) at n = 1 (as the engine since 1014).
# V: the CMY term recomputed here from the formula vs the engine's change of HFS1S in 1014 (ana1014.txt).
import os, re, math
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
EV = 4.135667696e-3   # ueV per MHz
t31 = open(os.path.join(D, '..', 'section-1231', 'out', 'ana1231.txt')).read(); H31 = float(re.search(r'HFS 1S\s+([0-9,.]+) MHz', t31).group(1).replace(',', ''))
t14 = open(os.path.join(D, '..', 'section-1014', 'out', 'ana1014.txt')).read(); m = re.search(r'HFS1S\s+([0-9.]+) -> ([0-9.]+) \(([-+0-9.]+) MHz', t14)
E0, E1, dE = float(m.group(1)), float(m.group(2)), float(m.group(3))
a = 7.2973525643e-3
mc2 = 0.51099895069e6 / 4.135667696e-9
z3, l2, p2, n = 1.2020569031595942, math.log(2), math.pi ** 2, 1
h = math.log(a / n)
Ehfs = (-5 / 24 * h + 1367 / (648 * p2) - 4297 / 3456 + (221 / 144 + .5 / p2) * l2 - 53 / (32 * p2) * z3 + 5 / (8 * n) - 85 / (96 * n ** 2)) / n ** 3
d6 = mc2 * a ** 6 * Ehfs
P(f'CMY (93), n 1: E_hfs {Ehfs:+.6f} m c^2 alpha^6 = {d6:+.4f} MHz; silnik 1014: HFS1S {E0:.4f} -> {E1:.4f} ({dE:+.4f} MHz)')
P(f"V (wzor wobec zmiany silnika 1014, do 1e-3 MHz): {d6 - dE:+.1e} -> {'TAK' if abs(d6 - dE) <= 1e-3 else 'NIE'}")
HA_ = H31 + d6; de = HA_ - E1
P(f'HFS 1S toru: konwencja 1231 {H31:,.3f} MHz (wobec silnika sprzed 1014 {H31 - E0:+.4f}); wariant A {HA_:,.3f} MHz = {299792.458 / HA_:.4f} mm = {HA_ * EV:.4f} ueV')
P(f"H1270 (GLOWNA): wariant A - silnik {de:+.4f} MHz = {de * EV:+.2e} ueV -> {'= silnik' if abs(de) <= .1 else 'rozne'}")
for ref, v, s in (('Ritter 1984', 203389.10, .74), ('Ishida 2014', 203394.2, math.hypot(1.6, 1.3))):
    P(f'  {ref}: {v:,.2f}({s:.2f}) MHz -> wariant A {HA_ - v:+.3f} MHz (z {(HA_ - v) / s:+.2f}), silnik {E1 - v:+.3f} (z {(E1 - v) / s:+.2f}); konwencja 1231 {H31 - v:+.3f} (z {(H31 - v) / s:+.2f})')
P('kanaly: HFS = o-Ps (tryplet, +1/4 E_hfs) - p-Ps (singlet, -3/4 E_hfs) -- roznica kanalow; kazdy kanal: o-Ps +{:.4f}, p-Ps {:+.4f} MHz wzgledem srodka'.format(d6 / 4, -3 * d6 / 4))
open(os.path.join(D, 'out', 'ana1270.txt'), 'w').write('\n'.join(OUT) + '\n')
