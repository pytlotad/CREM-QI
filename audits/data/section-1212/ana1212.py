# Audit 1212: classical dipole-dipole energy of the Ps singlet pair (s1 = -s2, |s| = 1/2) on the 2P torus (n 2, L 3/2, Langer), no runs.
# e- and e+ moments mu_i = q_i g mu_B s_i: antiparallel spins -> parallel moments m, |m| = g alpha / 4 (a.u., mu_B = alpha / 2).
# U = m^2 (1 - 3 (m.r)^2) / r^3.  Three orientations of m: (a) perpendicular to the orbit plane (spins along L, as 964 for o-Ps J = 2);
# (b) in the plane, uniformly in angle; (c) isotropic on the sphere.  Time averages on the Kepler ellipse by quadrature in the eccentric anomaly.
import os, mpmath as mp
mp.mp.dps = 30; D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t)
al = 1 / mp.mpf('137.035999177'); g = mp.mpf('2.00231930436'); mu = mp.mpf(1) / 2; n, L = 2, mp.mpf(3) / 2; HA = mp.mpf('6579683920.502')
a = n ** 2 / mu; e = mp.sqrt(1 - (L / n) ** 2)
def tav(f):  # time average over one period: dt ~ (1 - e cos E) dE, r = a (1 - e cos E), true anomaly phi
    def w(E):
        r = a * (1 - e * mp.cos(E)); phi = 2 * mp.atan2(mp.sqrt(1 + e) * mp.sin(E / 2), mp.sqrt(1 - e) * mp.cos(E / 2)); return f(r, phi) * (1 - e * mp.cos(E))
    return mp.quad(w, [0, mp.pi, 2 * mp.pi]) / (2 * mp.pi)
r3c = tav(lambda r, p: r ** -3); r3f = mu ** 3 / (n ** 3 * L ** 3); r3q = mu ** 3 / (n ** 3 * 1 * mp.mpf(1.5) * 2)
P(f'<r^-3> torus (2, 3/2): kwadratura {mp.nstr(r3c, 20)}, wzor mu^3 / (n^3 L^3) {mp.nstr(r3f, 20)}, QM (l = 1) {mp.nstr(r3q, 20)}, QM / klas. {mp.nstr(r3q / r3c, 12)}')
H_c = abs(r3c / r3f - 1) <= mp.mpf('1e-20'); P(f"H1212c: {'TAK' if H_c else 'NIE'}")
m2 = (g * al / 4) ** 2; MHZ = HA * mp.mpf(1)  # Ha -> MHz
Ua = m2 * r3c                                                   # (a) m perpendicular: (m.r) = 0
Ub_num = m2 * tav(lambda r, p: mp.quad(lambda th: 1 - 3 * mp.cos(th - p) ** 2, [0, 2 * mp.pi]) / (2 * mp.pi) / r ** 3)   # (b) in-plane uniform
Uc_num = m2 * tav(lambda r, p: mp.quad(lambda c: 1 - 3 * c ** 2, [-1, 1]) / 2 / r ** 3)                               # (c) sphere: <(m.r)^2> = 1/3
res = {'a (prostopadle do plaszczyzny)': Ua, 'b (w plaszczyznie, jednorodnie)': Ub_num, 'c (izotropowo)': Uc_num}
for k, U in res.items():
    f = U * MHZ; P(f'  U {k}: {mp.nstr(f, 10)} MHz = {mp.nstr(f * mp.mpf("4.135667696e-3"), 8)} ueV; z <r^-3> QM: {mp.nstr(f * r3q / r3c, 10)} MHz')
P(f"H1212i (GLOWNA): {'TAK' if abs(Uc_num * MHZ) <= 1e-12 and abs(Ua * MHZ) >= 100 and abs(Ub_num * MHZ) >= 100 else 'NIE'} (zero tylko przy izotropii orientacji pary)")
P(f'  linia 2^3S1 - 2^1P1 (1211: 10 798,677 MHz, regula S = 0) przy klasycznym czlonie: a {mp.nstr(10798.677 - Ua * MHZ, 9)}, b {mp.nstr(10798.677 - Ub_num * MHZ, 9)}, c {mp.nstr(10798.677 - Uc_num * MHZ, 9)} MHz; pomiar 11 180(6,4) [Ley 1994]')
P(f'  porownanie: LO b (tensor, 1201) +456,220 MHz; U(a) z <r^-3> QM / b_LO = {mp.nstr(Ua * MHZ * r3q / r3c / mp.mpf("456.220"), 8)}')
P('kanaly: tylko p-Ps (singlet 2^1P1); o-Ps (triplet) w 964 / 965')
open(os.path.join(D, 'out', 'ana1212.txt'), 'w').write('\n'.join(OUT) + '\n')
