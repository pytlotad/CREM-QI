# Audit 1278: principle I as a property of an explicit matter-wave field of Compton frequency (no runs, code unchanged).
# Carrier: per particle a wave of rest frequency m c^2 / hbar, gauge-coupled (q phi, q A), read relative to the state's E / hbar.
# Its phase rate along the motion is L + E (L = full Lagrangian incl. -sum m c^2 / gamma), which by Legendre equals sum p_can . v.
# R1: L + E - sum p_can . v = 0 (50 digits, random states): (a) NR two-body Coulomb with rest energies, (b) relativistic two-body static
#     Coulomb, (c) (b) + Darwin L_D, (d) charge in a static vector potential (p_can = p_kin + q A).
# R2: the Compton frequency drops out: adding -sum m c^2 to L changes E by +sum m c^2 and leaves L + E unchanged (also for (b), (c)).
# R3: the prototype clocks are this phase rate: local878 CLOCK 3 MODE 0 act = sum p.v (p_kin = p_can); local1159 MODE 1 CANON 1
#     act = sum p_kin . v - (1/(C^2 r))(u1.u2 + (u1.n)(u2.n)) = sum p_can . v (= sum p_kin . v + 2 L_D for q1 q2 = -1).
# R1s: the same exactly with sympy (Darwin energy, 2 L_D, no dependence on the rest-energy constant).
# R4: numbers entering the carrier: m_i, q_i, C (= 1/alpha), g_i, hbar -- all measured inputs by the 1019 criterion -> 0 new numbers.
import os, re, random, mpmath as mp, sympy as sp
# ---- symbolic part (sympy, exact): Legendre energy of the full Lagrangian (rest energies, relativistic kinetic, Coulomb, Darwin)
#      equals the textbook Darwin energy sum gamma m c^2 + q1 q2 / r + L_D (Landau-Lifshitz par. 65), the phase rate L + E equals
#      sum p_can . v, sum p_can . v - sum p_kin . v = 2 L_D, and L + E does not depend on the rest-energy constant.
def symbolic():
    m1, m2, c, Q = sp.symbols('m1 m2 c Q', positive=True)   # Q = q1 q2
    X = sp.symbols('x1:4'); V1 = sp.symbols('u1:4'); V2 = sp.symbols('w1:4'); R0 = sp.symbols('k0', real=True)
    r = sp.sqrt(sum(x ** 2 for x in X)); n = [x / r for x in X]
    d = lambda a, b: sum(ai * bi for ai, bi in zip(a, b))
    g1 = 1 / sp.sqrt(1 - d(V1, V1) / c ** 2); g2 = 1 / sp.sqrt(1 - d(V2, V2) / c ** 2)
    LD = Q / (2 * c ** 2 * r) * (d(V1, V2) + d(V1, n) * d(V2, n))
    L = -m1 * c ** 2 / g1 - m2 * c ** 2 / g2 - Q / r + LD + R0          # R0: arbitrary constant (rest-energy reference)
    pc1 = [sp.diff(L, v) for v in V1]; pc2 = [sp.diff(L, v) for v in V2]
    pv = d(pc1, V1) + d(pc2, V2); E = pv - L
    pk = d([g1 * m1 * v for v in V1], V1) + d([g2 * m2 * v for v in V2], V2)
    eD = sp.simplify(E - (g1 * m1 * c ** 2 + g2 * m2 * c ** 2 + Q / r + LD - R0))
    eC = sp.simplify(pv - pk - 2 * LD)
    eR = sp.simplify(sp.diff(L + E, R0))
    return eD, eC, eR
mp.mp.dps = 50; D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
random.seed(1278)
def rnd(lo, hi): return mp.mpf(lo) + (mp.mpf(hi) - mp.mpf(lo)) * mp.mpf(random.random())
dot = lambda a, b: a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
def grad_v(Lf, s, i):   # dL/dv_i (3-vector) by mpmath differentiation, other variables fixed
    out = []
    for c in range(3):
        def f(x, c=c):
            vv = [list(s['v'][0]), list(s['v'][1])]; vv[i][c] = x; return Lf(s['x'], vv)
        out.append(mp.diff(f, s['v'][i][c]))
    return out
C = mp.mpf(137); q1q2 = mp.mpf(-1)
def L_nr(x, v, M, rest=True):
    r = mp.sqrt(dot([x[1][k] - x[0][k] for k in range(3)], [x[1][k] - x[0][k] for k in range(3)]))
    return sum(M[i] * dot(v[i], v[i]) / 2 for i in range(2)) - q1q2 / r - (sum(M) * C * C if rest else 0)
def L_rel(x, v, M, rest=True, darwin=False):
    d = [x[1][k] - x[0][k] for k in range(3)]; r = mp.sqrt(dot(d, d)); n = [dk / r for dk in d]
    L = -sum(M[i] * C * C * mp.sqrt(1 - dot(v[i], v[i]) / (C * C)) for i in range(2)) - q1q2 / r
    if not rest: L += sum(M) * C * C
    if darwin: L += (q1q2 / (2 * C * C * r)) * (dot(v[0], v[1]) + dot(v[0], n) * dot(v[1], n))   # Darwin L_D for charges q1 q2
    return L
def L_A(x, v, M, rest=True):   # one charge q = -1 in static A(x) = B/2 (-y, x, 0) plus Coulomb of a fixed nucleus
    B = mp.mpf('0.37'); A = [-B / 2 * x[0][1], B / 2 * x[0][0], 0]; r = mp.sqrt(dot(x[0], x[0]))
    return -M[0] * C * C * mp.sqrt(1 - dot(v[0], v[0]) / (C * C)) + (-1) * dot(A, v[0]) + 1 / r + (0 if rest else M[0] * C * C)
def check(name, Lf, M, nbody):
    worst = mp.mpf(0); worst2 = mp.mpf(0)
    for _ in range(20):
        s = {'x': [[rnd(-3, 3) for _ in range(3)] for _ in range(2)], 'v': [[rnd(-0.3, 0.3) for _ in range(3)] for _ in range(2)]}
        if nbody == 1: s['v'][1] = [mp.mpf(0)] * 3
        Lr = lambda x, v: Lf(x, v, M, True); Lo = lambda x, v: Lf(x, v, M, False)
        pc = [grad_v(Lr, s, i) for i in range(nbody)]; pv = sum(dot(pc[i], s['v'][i]) for i in range(nbody))
        L = Lr(s['x'], s['v']); E = pv - L; res = (L + E) - pv
        pc2 = [grad_v(Lo, s, i) for i in range(nbody)]; pv2 = sum(dot(pc2[i], s['v'][i]) for i in range(nbody)); L2 = Lo(s['x'], s['v']); E2 = pv2 - L2
        worst = max(worst, abs(res)); worst2 = max(worst2, abs((L + E) - (L2 + E2)) / abs(pv), abs(E - E2 - sum(M[:nbody]) * C * C) / (sum(M[:nbody]) * C * C))
    P(f"  {name}: max |L + E - sum p_can.v| {mp.nstr(worst, 3)}; bez energii spoczynkowej: zmiana L + E {mp.nstr(worst2, 3)} (E przesuniete o sum m C^2)")
    return worst < mp.mpf('1e-30'), worst2 < mp.mpf('1e-30')
MH = mp.mpf('1836.15267343')
ok1 = ok2 = True
for sp, M in (('wodor', [MH, mp.mpf(1)]), ('Ps', [mp.mpf(1), mp.mpf(1)])):
    for name, Lf, nb in ((f'{sp} (a) NR Coulomb', L_nr, 2), (f'{sp} (b) relatywistyczny, Coulomb statyczny', L_rel, 2),
                         (f'{sp} (c) (b) + Darwin', lambda x, v, M, rest: L_rel(x, v, M, rest, True), 2)):
        a, b = check(name, Lf, M, nb); ok1 &= a; ok2 &= b
a, b = check('elektron (d) w statycznym A (p_can = p_kin + qA) + Coulomb', L_A, [mp.mpf(1), mp.mpf(1)], 1); ok1 &= a; ok2 &= b
P(f"R1 (faza fali Comptona wzgledem E = sum p_can . v, 50 cyfr, < 1e-30): {'TAK' if ok1 else 'NIE'}")
eD, eC, eR = symbolic()
P(f"  sympy: E_Legendre - (sum gamma m c^2 + q1q2/r + L_D) = {eD}; sum p_can.v - sum p_kin.v - 2 L_D = {eC}; d(L + E)/d(stala spoczynkowa) = {eR}")
R1s = eD == 0 and eC == 0 and eR == 0
P(f"R1s (to samo dokladnie, sympy: energia Darwina, 2 L_D, brak zaleznosci od energii spoczynkowej): {'TAK' if R1s else 'NIE'}")
P(f"R2 (czestosc Comptona wypada: L + E bez zmian przy dodaniu sum m C^2, < 1e-30): {'TAK' if ok2 else 'NIE'}")
# Darwin term check: sum p_can.v - sum p_kin.v = 2 L_D (degree-2 homogeneous in velocities), as the CANON line of local1159
s = {'x': [[rnd(-3, 3) for _ in range(3)] for _ in range(2)], 'v': [[rnd(-0.3, 0.3) for _ in range(3)] for _ in range(2)]}
M = [MH, mp.mpf(1)]; LD = lambda x, v: L_rel(x, v, M, True, True) - L_rel(x, v, M, True, False)
pD = sum(dot(grad_v(LD, s, i), s['v'][i]) for i in range(2)); d = [s['x'][1][k] - s['x'][0][k] for k in range(3)]; r = mp.sqrt(dot(d, d)); n = [dk / r for dk in d]
code = -(1 / (C * C * r)) * (dot(s['v'][0], s['v'][1]) + dot(s['v'][0], n) * dot(s['v'][1], n))
P(f"  czlon Darwina: sum (dL_D/dv).v = {mp.nstr(pD, 15)}, 2 L_D = {mp.nstr(2 * LD(s['x'], s['v']), 15)}, linia CANON local1159 = {mp.nstr(code, 15)}")
okD = abs(pD - code) < mp.mpf('1e-30') and abs(pD - 2 * LD(s['x'], s['v'])) < mp.mpf('1e-30')
src878 = open(os.path.join(D, '..', 'section-878', 'local878.cpp')).read(); src1159 = open(os.path.join(D, '..', 'section-1159', 'local1159.cpp')).read()
c878 = 'd.act = dot(q.p1, u1) + dot(q.p2, u2);' in src878 and 'if (CLOCK == 3) d.dphi = d.act;' in src878 and 'if (!MODE) return (1 / m) * p;' in src878
c1159 = ('d.act -= (1 / (C * C * rr)) * (dot(u1, u2) + dot(u1, n) * dot(u2, n));' in src1159 and 'if (CLOCK == 3) d.dphi = d.act;' in src1159)
P(f"  local878: act = sum p.v, MODE 0 p = m v (p_kin = p_can): {'T' if c878 else 'N'}; local1159: CANON odejmuje (1/(C^2 r))(u1.u2 + (u1.n)(u2.n)): {'T' if c1159 else 'N'}; zgodnosc z 2 L_D: {'T' if okD else 'N'}")
R3 = c878 and c1159 and okD
P(f"R3 (zegary prototypow = faza fali Comptona wzgledem E): {'TAK' if R3 else 'NIE'}")
P('R4 (liczby w nosniku): m_i (masy), q_i (ladunki), C = 1/alfa, g_i (spin, faza Thomasa-BMT), hbar (jednostka dzialania) -- wejscia mierzone wg kryterium 1019; '
  'regula: odniesienie E / hbar stanu i jednoznacznosc fazy (domkniecie 2 pi); nowych liczb 0 -> TAK (klasyfikacja, nie test)')
P('kanaly: wodor F = 0 / F = 1 i p-Ps / o-Ps maja ten sam nosnik; roznia je tylko czlony spinu w fazie (spinor, 1276), nie R1-R3')
open(os.path.join(D, 'out', 'chk1278.txt'), 'w').write('\n'.join(OUT) + '\n')
