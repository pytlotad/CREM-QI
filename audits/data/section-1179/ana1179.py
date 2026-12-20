# Audit 1179: classification of 2/3 in the hyperfine contact.  (1) classical magnetostatics: volume integral of B over a sphere
# enclosing a current loop vs enclosing a magnetic-charge pair (both with the same moment m), by numerical quadrature;
# (2) identity: prototype jump Delta J * mu / n^3 == Fermi (8 pi/3) delta term with |psi(0)|^2 = mu^3/(pi n^3);
# (3) leading-order splittings with coefficient 2/3, -1/3, 0 vs measurement, per channel: H 1S F=1 / F=0, Ps 1S o-Ps / p-Ps.
import math, random, numpy as np
from scipy import integrate, special
OUT = []
def P(t): OUT.append(t); print(t)
# (1) units mu0 = 1, I = 1; loop radius a in plane z = 0, centre at origin; sphere radius R = 1
a = 0.5; R = 1.0; m = math.pi * a * a
def Bz_loop(rho, z):
    # exact field of a circular loop (Jackson 5.37 / Smythe), mu0 I = 1
    k2 = 4 * a * rho / ((a + rho) ** 2 + z * z)
    K = special.ellipk(k2); E = special.ellipe(k2)
    return (1 / (2 * math.pi)) / math.sqrt((a + rho) ** 2 + z * z) * (K + (a * a - rho * rho - z * z) / ((a - rho) ** 2 + z * z) * E)
def integ_loop():
    f = lambda z, rho: 2 * math.pi * rho * Bz_loop(rho, z)
    tot = 0.0; err = 0.0
    for (r0, r1) in ((0.0, a), (a, R)):
        v, e = integrate.dblquad(f, r0, r1, lambda rho: -math.sqrt(max(R * R - rho * rho, 0)), lambda rho: math.sqrt(max(R * R - rho * rho, 0)),
                                 epsabs=1e-9, epsrel=1e-9)
        tot += v; err += e
    return tot, err
vL, eL = integ_loop()
# magnetic charges +-q at z = +-d/2, q d = m (mu0 = 1: B = q r/(4 pi r^3) per charge)
d = 0.4; q = m / d
def Bz_charge(rho, z, zc, qq): rr = (rho * rho + (z - zc) ** 2) ** 1.5; return qq * (z - zc) / (4 * math.pi * rr)
def integ_charges():
    f = lambda z, rho: 2 * math.pi * rho * (Bz_charge(rho, z, d / 2, q) + Bz_charge(rho, z, -d / 2, -q))
    v, e = integrate.dblquad(f, 0, R, lambda rho: -math.sqrt(R * R - rho * rho), lambda rho: math.sqrt(R * R - rho * rho), epsabs=1e-9, epsrel=1e-9)
    return v, e
vC, eC = integ_charges()
P('== (1) magnetostatyka klasyczna (mu0 = 1, m = %.6f): calka B_z po kuli R = 1 / (mu0 m)' % m)
P(f'   petla pradowa (a = {a}): {vL / m:+.6f}  (bl. kwadr. {eL / m:.1e});  2/3 = {2 / 3:.6f}')
P(f'   para ladunkow magnetycznych (d = {d}): {vC / m:+.6f}  (bl. kwadr. {eC / m:.1e});  -1/3 = {-1 / 3:.6f}')
okD = abs(vL / m - 2 / 3) <= 1e-3 and abs(vC / m + 1 / 3) <= 1e-3
# (2) identity on random masses / g / n
random.seed(1179); worst = 0.0
for _ in range(200):
    m1 = 10 ** random.uniform(-1, 4); m2 = 10 ** random.uniform(-1, 4); g1 = random.uniform(-6, 6); g2 = random.uniform(-6, 6); n = random.randint(1, 5); C = 137.035999084
    mu = m1 * m2 / (m1 + m2)
    proto = (2 / 3) * g1 * g2 * mu * mu / (m1 * m2 * C * C) * mu / n ** 3
    fermi = (8 * math.pi / 3) * g1 * g2 / (4 * m1 * m2 * C * C) * mu ** 3 / (math.pi * n ** 3)
    worst = max(worst, abs(proto / fermi - 1))
P(f'== (2) tozsamosc: skok prototypu dJ*mu/n^3 wobec czlonu delta Fermiego (8pi/3) z |psi(0)|^2 = mu^3/(pi n^3); 200 losowan: max |iloraz - 1| = {worst:.1e}')
okI = worst <= 1e-12
# (3) leading order, coefficient c in place of 2/3 (c = 2/3 current loop, -1/3 magnetic charges, 0 no delta term)
al = 7.2973525693e-3; Ha = 6.579683920502e9  # MHz (CODATA 2018)
mp = 1836.15267343; gp = 5.5856946893; ae = 1.15965218128e-3
muH = mp / (1 + mp)
H_meas = 1420.405751768; Ps_meas = 203389.10; Ps_err = 0.74   # Hellwig et al. 1970; Ritter et al. PRA 30, 1331 (1984) [MHz]
uev = 4.135667696e-3; cm = 29979.2458  # MHz*cm
P('== (3) rzad wiodacy, wspolczynnik c zamiast 2/3; F=1 - F=0 (H 1S) i o-Ps - p-Ps (Ps 1S); dodatnie = stan trypletowy wyzej')
res = {}
for c, lab in ((2 / 3, '2/3 (petla pradowa)'), (-1 / 3, '-1/3 (ladunki magnetyczne)'), (0.0, '0 (bez czlonu delta)')):
    EF = c * 2 * gp * muH ** 3 / (mp) * al * al * Ha          # F=1 - F=0 = E_F * (1/4 - (-3/4)) = E_F
    EFa = EF * (1 + ae)
    Ps_c = c * 4 / (1 * 1) * 0.5 ** 3 * al * al * Ha        # contact, g1 g2 = 4, mu = 1/2
    Ps_ann = 0.25 * al * al * Ha                             # virtual annihilation (import #11 / table 1019), triplet only
    Ps = Ps_c + Ps_ann
    res[lab] = (EF, EFa, Ps)
    P(f'   c = {lab}:')
    P(f'     H : F=1 {+0.25 * EF:+.4f}, F=0 {-0.75 * EF:+.4f} MHz; odstep {EF:+.4f} MHz (z a_e {EFa:+.4f}) = {cm / EF if EF else float("inf"):.4f} cm = {EF * uev:+.4f} ueV;'
      f' wobec pomiaru {H_meas:.6f} MHz: {EFa / H_meas - 1:+.2e} (z a_e)')
    P(f'     Ps: o-Ps {0.25 * Ps_c + Ps_ann:+.1f}, p-Ps {-0.75 * Ps_c:+.1f} MHz; odstep {Ps:+.1f} MHz = {cm / Ps if Ps else float("inf"):.5f} cm = {Ps * uev:+.2f} ueV;'
      f' wobec pomiaru {Ps_meas:.2f}({Ps_err:.2f}) MHz: {Ps / Ps_meas - 1:+.2e}')
EF, EFa, Ps = res['2/3 (petla pradowa)']
okM = abs(EFa / H_meas - 1) <= 1e-2 and abs(Ps / Ps_meas - 1) <= 1e-2
okX = all(abs(v[1] / H_meas - 1) > 0.3 and abs(v[2] / Ps_meas - 1) > 0.3 for k, v in res.items() if not k.startswith('2/3'))
P(f'H1179d: {"TAK" if okD else "NIE"}'); P(f'H1179i: {"TAK" if okI else "NIE"}'); P(f'H1179m: {"TAK" if okM else "NIE"}'); P(f'H1179x: {"TAK" if okX else "NIE"}')
P(f'H1179g: {"TAK -- 2/3 klasyczne (Maxwell, petla pradowa), wybor potwierdzony pomiarem" if okD and okI and okM and okX else "NIE"}')
open('out/ana1179.txt', 'w').write('\n'.join(OUT) + '\n')
