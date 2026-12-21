# Audit 1222: decomposition of Ps n=2 triplet nu_J into centroid c, spin-orbit a and tensor t (QM angular factors) -- measurement vs track 1116.
# spin_J = c - nu_J = a X_J + t T_J, X_J = <L.S> = -2, -1, +1, T_J = <S12> = -4, +2, -2/5 (J = 0, 1, 2; rule Q angular algebra, as 820).
import os, math
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(s): OUT.append(s); print(s)
def chk(f, s): assert s in open(os.path.join(D, '..', f)).read(), (f, s)
chk('section-1214/out/ana1214.txt', 'SO x 9/8 +4112.544 MHz'); chk('section-1214/out/ana1214.txt', 'tensor T0 -457.393 MHz')
chk('section-1214/out/ana1214.txt', 'spin +457.308 MHz'); chk('section-1215/out/ana1215.txt', '= +10958.030 MHz')
SO, T0, AP, c_p = 4112.544, -457.393, 457.308, 10958.030
MEAS = {0: (18501.02, 0.61, 'Gurung 2020'), 1: (13012.42, math.hypot(0.67, 1.54), 'Hagena 1993'), 2: (8627.94, 0.95, 'Sheldon 2023')}
X = {0: -2, 1: -1, 2: 1}; T = {0: -4.0, 1: 2.0, 2: -0.4}; W = {J: 2 * J + 1 for J in X}
# solve c, a, t: c = weighted centroid (sum (2J+1) X_J = sum (2J+1) T_J = 0), then a, t from two differences
def solve(nu):
    c = sum(W[J] * nu[J] for J in X) / 9
    # c - nu_J = a X_J + t T_J for J = 1, 2 (J = 0 follows)
    s1, s2 = c - nu[1], c - nu[2]; det = X[1] * T[2] - X[2] * T[1]
    a = (s1 * T[2] - s2 * T[1]) / det; t = (X[1] * s2 - X[2] * s1) / det; return c, a, t
nu = {J: MEAS[J][0] for J in X}; c, a, t = solve(nu)
var = [0, 0, 0]
for J in X:
    d = dict(nu); d[J] += MEAS[J][1]; c2, a2, t2 = solve(d)
    for i, (u, v) in enumerate(((c, c2), (a, a2), (t, t2))): var[i] += (v - u) ** 2
sc, sa, st = (math.sqrt(v) for v in var)
res0 = c - nu[0] - (a * X[0] + t * T[0])
P(f'pomiar: c {c:.3f}({sc:.3f}), a {a:.3f}({sa:.3f}), t {t:.3f}({st:.3f}) MHz; spojnosc 3 rownan (J 0 z c, a, t): {res0:+.3e} MHz (tozsamosc przy rozwiazaniu dokladnym)')
aP = SO / 1.5; tP = -T0
P(f'tor 1116: a_P = SO x 9/8 / 1,5 = {aP:.3f} (dlugosci QM sqrt2 sqrt2 zamiast Langer 3/2 x |S| klasyczne 1; model wektorowy a = SO/2 = {SO / 2:.3f}); t_P = -T0 = {tP:.3f} (AP {AP:.3f}); c_P = {c_p:.3f}')
ra, rt, rc = a / aP, t / tP, c_p / c
P(f'H1222a: a / a_P = {ra:.5f} ({(ra - 1) / (sa / aP):+.2f} sigma pomiaru) -> {"TAK" if abs(ra - 1) <= 0.01 else "NIE"}')
P(f'H1222t: t / t_P = {rt:.5f} ({(rt - 1) / (st / tP):+.2f} sigma pomiaru); t / AP = {t / AP:.5f} -> {"TAK" if abs(rt - 1) <= 0.01 else "NIE"}')
P(f'raport: c_P / c = {rc:.5f} (c_P - c = {c_p - c:+.3f} MHz)')
ok = True; MHz2 = 299792458e3 / 1e6
for J in (0, 1, 2):
    v = c_p - (aP * X[J] + tP * T[J]); vv = c_p - (SO / 2 * X[J] + (-T0) * 0 + T0 * (1 - 1.5 * (0.75 if J else 0)))
    m, s, ref = MEAS[J]; ok &= abs(v / m - 1) <= 0.03
    P(f'  nu{J}: dlugosci QM {v:.3f} MHz = {MHz2 / v:.4f} mm = {v * 4.135667696e-3:.4f} ueV; pomiar {m} ({ref}): {v - m:+.3f} MHz ({v / m - 1:+.4f}); '
      f'model wektorowy {vv:.3f} ({vv / m - 1:+.4f}); bez czesci c: {v - c_p + c - m:+.3f} MHz')
P(f'H1222v (GLOWNA): wszystkie trzy nu_J w 3 % -> {"TAK" if ok else "NIE"}')
P('kanaly: o-Ps (tryplet nu_J); p-Ps -- 2^3S1 - 2^1P1 = c bez czesci spinowej (1213, 1215), tu bez zmian')
open(os.path.join(D, 'out', 'ana1222.txt'), 'w').write('\n'.join(OUT) + '\n')
