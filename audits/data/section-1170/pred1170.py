# Audit 1170: analytic predictions for psi/chi fields written in PHYSICAL (lab, centre-of-mass) space instead of the
# configuration space of r = x2 - x1.  No CREM runs.  Variants: K (current), A (own phase, self read), B (pair phase,
# self read), C (own phase, partner reads).  Writes out/pred1170.txt.  Non-relativistic Kepler orbits (order alpha^0).
import math, random
HA = 6579683920.502            # MHz per hartree
SYS = {'H': 1836.15267343, 'Ps': 1.0}   # M1 (nucleus / positron), M2 = 1 (electron)
ST = [('1116', '1S', 1, 1.0), ('1116', '2P1/2', 2, 1.0), ('1116', '2P3/2', 2, 2.0),
      ('1133', '1S', 1, 0.5), ('1133', '2S', 2, 0.5), ('1133', '2P', 2, 1.5)]
NU = 20000
out = []
def P(s=''): out.append(s); print(s)

def orbit(mu, n, L):
    a = n * n / mu; e = math.sqrt(max(0.0, 1 - (L / n) ** 2)); b = a * math.sqrt(1 - e * e)
    w = mu / n ** 3                # mean motion
    pts = []
    for k in range(NU):
        u = 2 * math.pi * (k + 0.5) / NU
        x = a * (math.cos(u) - e); y = b * math.sin(u)
        du_dt = w / (1 - e * math.cos(u))
        vx = -a * math.sin(u) * du_dt; vy = b * math.cos(u) * du_dt
        pts.append((u, x, y, vx, vy, 1 - e * math.cos(u)))   # last = dt weight (dt ~ (1 - e cos u) du)
    return a, e, pts

def actions(M1, M2, n, L):
    M = M1 + M2; mu = M1 * M2 / M; a, e, pts = orbit(mu, n, L)
    du = 2 * math.pi / NU; w = mu / n ** 3
    J = J1 = J2 = Jr = Jr1 = Jr2 = 0.0
    for (u, x, y, vx, vy, g) in pts:
        dt = g * du / w
        px, py = mu * vx, mu * vy                      # relative momentum; p2 = +p, p1 = -p
        v1x, v1y = -(M2 / M) * vx, -(M2 / M) * vy; v2x, v2y = (M1 / M) * vx, (M1 / M) * vy
        J1 += (-px * v1x - py * v1y) * dt; J2 += (px * v2x + py * v2y) * dt; J += (px * vx + py * vy) * dt
        r = math.hypot(x, y); nx, ny = x / r, y / r
        pr = px * nx + py * ny; vr = vx * nx + vy * ny
        Jr += pr * vr * dt; Jr1 += pr * (-(M2 / M) * vr) * (-1) * dt; Jr2 += pr * ((M1 / M) * vr) * dt
    tp = 2 * math.pi
    return J / tp, J1 / tp, J2 / tp, Jr / tp, Jr1 / tp, Jr2 / tp

P('# 1170 pred: K = pole w przestrzeni r = x2 - x1 (stan obecny); A/B/C = pola w przestrzeni fizycznej (srodek masy)')
P('== H1170q(1): podzial dzialania pary miedzy czastki (kwadratura po orbicie Keplera, NU %d)' % NU)
qmax = 0.0
for s, M1 in SYS.items():
    M = M1 + 1.0
    for (ent, nm, n, L) in ST:
        J, J1, J2, Jr, Jr1, Jr2 = actions(M1, 1.0, n, L)
        f1, f2 = 1.0 / M, M1 / M
        d = max(abs(J1 / J - f1), abs(J2 / J - f2), abs(Jr1 / Jr - f1) if Jr > 1e-12 else 0, abs(Jr2 / Jr - f2) if Jr > 1e-12 else 0, abs(J - n))
        qmax = max(qmax, d)
        P('%-3s %s %-6s n %d L %.1f: J %.12f  J1/J %.12f (M2/M %.12f)  J2/J %.12f  Jr %.6f  Jr2/Jr %s' % (s, ent, nm, n, L, J, J1 / J, f1, J2 / J, Jr, ('%.12f' % (Jr2 / Jr)) if Jr > 1e-12 else '-'))
P('max odchylka |J_i/J - M_j/M|, |J - n|: %.2e' % qmax)

P('\n== Wariant A (kazda czastka: wlasna faza p_i.v_i, czyta wlasny slad; cel 2 pi n_i)')
M1 = SYS['H']; M = M1 + 1; mu = M1 / M; fe = M1 / M; fp = 1 / M
JA1, JA2 = 1 / fe, 2 / fe
dK = 0.5 * mu * (1 - 1 / 4.0); dA = 0.5 * mu * (1 / JA1 ** 2 - 1 / JA2 ** 2)
shA = (dA - dK) * HA
P('H: elektron J_e = %.12f J -> blokada J_e = n daje J = n (1 + m_e/M_p) = n * %.12f (odchylka %.3e > tolerancja blokady 2,4e-5)' % (fe, 1 / fe, 1 / fe - 1))
P('H: proton J_p = %.6e J -> J_p = n_p >= 1 wymaga J >= %.1f: proton nie blokuje sie w zadnym stanie n <= 3' % (fp, 1 / fp))
P('H: 1S-2S (rzad alfa^0): K %.6f MHz, A %.6f MHz, przesuniecie A - K %+.6e MHz = %+.6e nm-rownowaznie wzgl. %.3e, = %+.4e ueV' % (dK * HA, dA * HA, shA, (dA - dK) / dK, shA * 4.135667696e-3))
P('   pomiar 1S-2S wodoru: 2 466 061 413 187,035(10) kHz (Parthey i in., PRL 107, 203001 (2011)); silnik od pomiaru 4-5e-9 = ok. 12 MHz')
P('   |A - K| / 12 MHz = %.3e' % (abs(shA) / 12.0))
nm_K = 299792458.0 / (dK * HA * 1e6) * 1e9; nm_A = 299792458.0 / (dA * HA * 1e6) * 1e9
P('   dlugosc fali 1S-2S: K %.6f nm, A %.6f nm; energia K %.6f eV, A %.6f eV' % (nm_K, nm_A, dK * 27.211386245988, dA * 27.211386245988))
muP = 0.5
P('Ps: kazda czastka J_i = J/2 -> J = 2 n_i: dozwolone J = 2, 4, 6, ... ; stan n = 1 (J = 1) nie istnieje')
dKP = 0.5 * muP * (1 - 0.25); dAP = 0.5 * muP * (1 / 4.0 - 1 / 16.0)
P('Ps: 1S-2S K %.4f MHz (%.4f nm, %.6f eV); w A najnizsze przejscie J 2 -> 4: %.4f MHz (%.4f nm, %.6f eV), stosunek %.4f' % (dKP * HA, 299792458.0 / (dKP * HA * 1e6) * 1e9, dKP * 27.211386245988, dAP * HA, 299792458.0 / (dAP * HA * 1e6) * 1e9, dAP * 27.211386245988, dAP / dKP))
P('   pomiar 1S-2S Ps: 1 233 607 216,4(3,2) MHz (Fee i in., PRL 70, 1397 (1993); wartosc z pamieci, niezweryfikowana online)')
P('chi (A): J_r,i = (M_j/M) J_r; Langer J_r,e = n_r + 1/2 -> H: J_r = (n_r + 1/2) * %.12f; Ps: J_r = 2 n_r + 1 (nieparzyste)' % (1 / fe))
P('kanaly: rzad alfa^0, bez spinu -> F = 0 i F = 1 (H), p-Ps i o-Ps identycznie')

P('\n== Wariant B (kazda czastka: faza PARY, czyta wlasny slad) -- tozsamosc z K')
random.seed(1170); bmax = 0.0
for s, M1 in SYS.items():
    M = M1 + 1.0; W = 0.5 * M / M1
    tr = [((random.uniform(-4, 4), random.uniform(-4, 4)), random.uniform(0, 2 * math.pi)) for _ in range(200)]
    phi = 0.7
    def gradK(r):
        gx = gy = 0.0
        for (rw, ph) in tr:
            dx, dy = r[0] - rw[0], r[1] - rw[1]; g = math.exp(-(dx * dx + dy * dy) / (2 * W * W)) * math.cos(ph - phi)
            gx += -dx / (W * W) * g; gy += -dy / (W * W) * g
        return gx, gy
    for (sgn, sc) in ((+1, M1 / M), (-1, 1.0 / M)):   # particle 2: x = +(M1/M) r ; particle 1: x = -(M2/M) r
        s_ = sgn * sc; Wl = abs(s_) * W; kap = sc
        for _ in range(20):
            r = (random.uniform(-4, 4), random.uniform(-4, 4)); x = (s_ * r[0], s_ * r[1])
            gx = gy = 0.0
            for (rw, ph) in tr:
                xw = (s_ * rw[0], s_ * rw[1]); dx, dy = x[0] - xw[0], x[1] - xw[1]
                g = math.exp(-(dx * dx + dy * dy) / (2 * Wl * Wl)) * math.cos(ph - phi)
                gx += -dx / (Wl * Wl) * g; gy += -dy / (Wl * Wl) * g
            Fb = (kap * gx, kap * gy); Fk = gradK(r); want = (sgn * Fk[0], sgn * Fk[1])
            bmax = max(bmax, abs(Fb[0] - want[0]) / (1e-300 + abs(want[0]) + abs(want[1])), abs(Fb[1] - want[1]) / (1e-300 + abs(want[0]) + abs(want[1])))
P('B = K przy W_i = (M_j/M) W, kappa_i = (M_j/M) kappa, faza pary: max odchylka sily wzgl. %.2e (H i Ps, 200 sladow, 20 punktow, obie czastki)' % bmax)
P('   faza pary w punkcie czastki i zawiera p_j.v_j partnera -> nielokalna; W_i, kappa_i zaleza od masy partnera')

P('\n== Wariant C (wlasna faza, czyta partner): geometria torow')
cmin = 1.0
for s, M1 in SYS.items():
    M = M1 + 1.0; mu = M1 / M; WK = 0.5 / mu
    for (ent, nm, n, L) in ST:
        a, e, pts = orbit(mu, n, L)
        T2 = [((M1 / M) * x, (M1 / M) * y, g) for (u, x, y, vx, vy, g) in pts[::10]]       # electron
        T1 = [(-(1 / M) * x, -(1 / M) * y) for (u, x, y, vx, vy, g) in pts[::10]]           # partner
        res = []
        for W in (WK, WK / M * M1 if s == 'H' else WK / 2):
            wmax = 0.0; frac = 0.0; tot = 0.0
            for (x, y, g) in T2:
                d2 = min((x - p[0]) ** 2 + (y - p[1]) ** 2 for p in T1)
                wmax = max(wmax, math.exp(-d2 / (2 * W * W))); tot += g; frac += g * (d2 < W * W)
            res.append((W, wmax, frac / tot))
        P('%-3s %s %-6s e %.3f: ' % (s, ent, nm, e) + '; '.join('W %.4f: max wagi %.3e, czas w W %.3f' % r_ for r_ in res))
for (ent, nm, n, L) in ST:
    M1 = SYS['H']; M = M1 + 1; mu = M1 / M; a, e, pts = orbit(mu, n, L); rp = a * (1 + e) / M
    P('H %s %-6s: promien toru protonu <= %.3e bohr = %.3e W_K; faza protonu na obieg elektronu 2 pi * %.3e' % (ent, nm, rp, rp / (0.5 / mu), n / M))
P('H: slad protonu to plama w srodku masy (szerokosc W), faza prawie stala -> elektron czyta pole centralne bez pamieci wlasnej drogi; brak warunku na J (hipoteza, do biegow)')
P('Ps kolowe (e = 0): tory pokrywaja sie; pozyton mija punkt elektronu po T/2 + mT; wlasna faza rosnie o pi J na obieg (J_i = J/2):')
P('   roznica faz delta + pi J (1/2 + m); zgodnosc dla wszystkich m wymaga pi J = 2 pi k -> J parzyste; 1S kolowe (J 1) wykluczone, 2P3/2 (J 2) mozliwe')
P('Ps eliptyczne: tor pozytonu = odbicie elipsy elektronu przez ognisko; wspolne tylko punkty przeciecia (czas w W jak wyzej)')
open('out/pred1170.txt', 'w').write('\n'.join(out) + '\n')
