# Audit 1408: Stark quenching of hydrogen 2S by a static field -- rule Q (2S has an intra-shell partner L 3/2 at n = 2) against the rule of
# rigid periapsis (1398: the periapsis direction does not couple to the field -> no intra-shell term).  Offline, qualitative measurement:
# Lamb, Retherford, Phys. Rev. 79, 549 (1950), Sec. 23: "An electrostatic field produced by a voltage of 25 volts or more was sufficient to
# quench practically all of the metastable atoms" (wires E, geometry not given; most probable speed 8e5 cm/s, Sec. 12).
# Weak-field (Bethe-Lamb) rate: G = G2p * F^2 * [ (z2/3) / (dL^2 + G2p^2/4) + (2 z2/3) / (dFS^2 + G2p^2/4) ],  z2 = |<2p0|z|2s>|^2 (a0^2),
# F in angular-frequency units e a0 F / hbar.  Measured inputs: Lamb shift 1057.845(9) MHz (Lundeen, Pipkin 1981), 2S1/2-2P3/2 9911.200(12) MHz
# (Hagley, Pipkin 1994), tau 2p 1.600(4) ns (Bickel, Goodman 1966).
import math, itertools
EA0 = 1.602176634e-19 * 0.529177210903e-10 * 100.0 / 1.054571817e-34   # e a0 (1 V/cm) / hbar, rad/s
G2p = 1.0 / 1.600e-9; dL = 2 * math.pi * 1057.845e6; dFS = 2 * math.pi * 9911.200e6
def rate(z2, F):
    w = EA0 * F
    return G2p * w * w * ((z2 / 3.0) / (dL ** 2 + G2p ** 2 / 4) + (2 * z2 / 3.0) / (dFS ** 2 + G2p ** 2 / 4))
def zsq_torus(n, L):   # static dipole of a Kepler torus (3/2) a e, a = n^2; projection on the field for s -> p0 by the rule-B weight 1/3
    e = math.sqrt(1 - (L / n) ** 2); d = 1.5 * n * n * e
    return d * d / 3.0, d
# rigid periapsis: no intra-shell term; inter-shell upper bound: 10 x (2s -> 3p mixing with |d| <= 10 a0, Delta E = 5/72 Ha, G3p <= 2e8 s^-1)
HA = 4.3597447222071e-18 / 1.054571817e-34   # rad/s per Hartree
def rate_S(F):
    w = EA0 * F; dE = 5.0 / 72.0 * HA
    return 10 * 2e8 * (10 * w / dE) ** 2
out = []
V = [('R  regula Q + B (srodek n 2, L 1)', zsq_torus(2, 1.0)), ('T1 torus L 1/2', zsq_torus(2, 0.5)), ('T3 torus L 3/2', zsq_torus(2, 1.5))]
for name, (z2, d) in V:
    out.append('%-34s dipol %.4f a0, |<2p0|z|2s>|^2 = %.4f a0^2 (QM 9 -- teoria); wspolczynnik G/F^2 = %.1f s^-1 (V/cm)^-2; czas gaszenia przy 10 V/cm %.3e s'
               % (name, d, z2, rate(z2, 1.0), 1.0 / rate(z2, 10.0)))
out.append('%-34s wspolczynnik <= %.3e s^-1 (V/cm)^-2 (gorna granica); czas gaszenia przy 10 V/cm >= %.3e s' % ('S  sztywny peryapsis (1398)', rate_S(1.0), 1.0 / rate_S(10.0)))
# geometry box (from prereg): gap g 0.1-1 cm (F = 25/g V/cm), length in field 0.1-2 cm, speed 4e5-1.6e6 cm/s
box = list(itertools.product((0.1, 1.0), (0.1, 2.0), (4e5, 1.6e6)))
def surv(G):
    vals = [math.exp(-G(25.0 / g) * l / v) for g, l, v in box]
    return min(vals), max(vals)
for name, (z2, d) in V:
    lo, hi = surv(lambda F, z2=z2: rate(z2, F))
    out.append('przezywalnosc w pudle geometrii, %-34s min %.3e  max %.3e' % (name, lo, hi))
loS, hiS = surv(rate_S)
out.append('przezywalnosc w pudle geometrii, %-34s min %.9f  max %.9f' % ('S  sztywny peryapsis', loS, hiS))
loR, hiR = surv(lambda F: rate(V[0][1][0], F))
out.append('H1408 (GLOWNA: sztywny peryapsis sprzeczny z pomiarem -- min przezywalnosci S > 0,9): %s' % ('TAK' if loS > 0.9 else 'NIE'))
out.append('H1408q (regula Q + B zgodna -- min przezywalnosci R <= 0,1): %s' % ('TAK' if loR <= 0.1 else 'NIE'))
out.append('kanaly: wodor F = 0 = F = 1 z konstrukcji (nadsubtelna 2S pominieta); p-Ps, o-Ps nie liczone (brak pomiaru gaszenia; partnerzy 2^1P1 / 2^3PJ)')
print('\n'.join(out))
