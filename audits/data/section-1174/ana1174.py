# Audit 1174: where does the flux c in the annihilation rule sigma v = pi (r1 + r2)^2 c (1050) come from?  No runs, engine unchanged.
# Routes: W dimensional analysis (velocity from e^2, m, c only), S isotropic flux through the contact sphere, C Coulomb fall to
# contact, D detailed balance with pair creation (model has no pair-creation rule -> not applicable), F flux factor u/c fixed by the
# measured lifetimes of p-Ps and o-Ps (engine lifetimes with u = c times c/u).  Writes out/ana1174.txt.
import random, math
from mpmath import mp, mpf, sqrt, pi, matrix, lu_solve
mp.dps = 30; OUT = []
def P(t): OUT.append(t); print(t)
al = mpf(1) / mpf('137.035999177')
P('== W: predkosc z (e^2, m, c) bez hbar: wykladniki [M, L, T]: e^2 = [1, 3, -2], m = [1, 0, 0], c = [0, 1, -1]')
A = matrix([[1, 1, 0], [3, 0, 1], [-2, 0, -1]]); x = lu_solve(A, matrix([0, 1, -1]))
P(f'   rozwiazanie (a, b, g) = ({x[0]}, {x[1]}, {x[2]}) -> v = c jedyna (wyznacznik {mp.det(A)})')
P('   z hbar: v = c alpha^k dla dowolnego k (alpha = e^2/(hbar c) bezwymiarowe) -> rodzina predkosci, np. alpha c (Ps n 1)')
# engine lifetimes (u = c) and measurements
tP, tO = mpf('125.161'), mpf('142.046')                                  # ps, ns (engine, Model.md 2036-2038)
GP, sGP = mpf('7990.9'), mpf('1.7')                                      # us^-1, Al-Ramadhan & Gidley PRL 72, 1632 (1994)
GO, sGO = mpf('7.0404'), sqrt(mpf('0.0010') ** 2 + mpf('0.0008') ** 2)   # us^-1, Vallery, Zitzewitz, Gidley PRL 90, 203402 (2003)
mP, smP = 1e6 / GP, 1e6 / GP * sGP / GP; mO, smO = 1e3 / GO, 1e3 / GO * sGO / GO
P(f'== pomiary: p-Ps {mP:.4f}({smP:.4f}) ps; o-Ps {mO:.4f}({smO:.4f}) ns; silnik (u = c): {tP} ps, {tO} ns')
fP, sfP = tP / mP, tP / mP * smP / mP; fO, sfO = tO / mO, tO / mO * smO / mO
P(f'== F: czynnik strumienia u/c z pomiaru (u/c = tau_silnik / tau_pomiar): p-Ps {fP:.6f}({sfP:.6f}), o-Ps {fO:.6f}({sfO:.6f})')
zP, zO = (fP - 1) / sfP, (fO - 1) / sfO; P(f'   odchylka od 1: p-Ps {zP:+.2f} sigma, o-Ps {zO:+.2f} sigma')
# candidate velocities
Rc = mpf(1)   # contact d = 2 r_e; Coulomb fall from rest at infinity, centre-of-mass frame
gam = 1 + mpf(1) / 4                      # 2 gamma m c^2 - e^2/d = 2 m c^2, d = 2 r_e -> gamma = 1 + r_e/(2 d) = 1.25
v = sqrt(1 - 1 / gam ** 2); vrel_rel = 2 * v / (1 + v * v)
cand = [('alpha c (Ps n 1, predkosc wzgledna)', al), ('alpha c / 2 (Ps n 2)', al / 2), ('4/3 (izotropowe, 1051)', mpf(4) / 3),
        ('1,62411 (drganie 718, 1051)', mpf('1.62411')), ('0,81184 (skladowa wzdluz linii, 1051)', mpf('0.81184')), ('4/pi (okrag Becka, 1051)', 4 / pi),
        ('spadek kulombowski, wzgl. relatywistycznie', vrel_rel), ('spadek, 2v', 2 * v), ('spadek nierelatywistycznie sqrt 2', sqrt(2)),
        ('wartosc wlasna Diraca wzdluz linii (1051)', mpf(1))]
P('== kandydaci u/c: tau p-Ps [ps], tau o-Ps [ns], odchylka [sigma]')
ex = []
for nm, u in cand:
    a, b = tP / u, tO / u; za, zb = (a - mP) / smP, (b - mO) / smO; ex.append((nm, u, min(abs(za), abs(zb))))
    P(f'   {nm:44s} u/c {float(u):.6f}: {float(a):12.4f} ps ({float(za):+.3e} s), {float(b):12.4f} ns ({float(zb):+.3e} s)')
P(f'== C: spadek z spoczynku do d = 2 r_e: gamma {gam}, v kazdej {float(v):.4f} c, wzgledna {float(vrel_rel):.4f} c (relat.), {float(2 * v):.4f} c (2v)')
random.seed(1174); N = 4_000_000; R = 1.0; L = 4.0; hits = 0
for _ in range(N):   # S: isotropic unit-speed particles in a box crossing a sphere of radius R per unit time and density
    z = random.uniform(-1, 1); ph = random.uniform(0, 2 * math.pi); s = math.sqrt(1 - z * z); d = (s * math.cos(ph), s * math.sin(ph), z)
    p = (random.uniform(-L, L), random.uniform(-L, L), random.uniform(-L, L)); r2 = sum(q * q for q in p)
    if r2 <= R * R: continue
    bdot = sum(p[i] * d[i] for i in range(3)); disc = bdot * bdot - (r2 - R * R)
    if disc < 0: continue
    t1 = -bdot - math.sqrt(disc)
    if 0 <= t1 <= 1.0: hits += 1
rate = hits / (1.0 * N / (2 * L) ** 3)
P(f'== S: strumien izotropowy predkosci 1 przez sfere R 1: MC {rate:.4f} na jednostke gestosci i czasu, wzor n u/4 * 4 pi R^2 = pi R^2 u = {math.pi:.4f}; wzgl. {rate / math.pi - 1:+.4f}')
P('== D: model nie ma reguly tworzenia par (grep Model.md: brak Breita-Wheelera) -> rownowaga szczegolowa nie do sprawdzenia')
okW = abs(x[0]) < 1e-20 and abs(x[1]) < 1e-20 and abs(x[2] - 1) < 1e-20
okF = abs(zP) <= 3 and abs(zO) <= 3; okX = all(z > 100 for nm, u, z in ex if abs(u - 1) > 1e-9)
okS = abs(rate / math.pi - 1) <= 0.02
P(f'H1174w: {"TAK" if okW else "NIE"} (c jedyna predkosc bez hbar)')
P(f'H1174f: {"TAK" if okF else "NIE"} (u/c = 1 w 3 sigma w obu kanalach); wykluczenie kandydatow != 1 o > 100 sigma: {"TAK" if okX else "NIE"} (min ' + ', '.join(f'{float(z):.0f}' for nm, u, z in ex if abs(u - 1) > 1e-9) + ')')
P(f'H1174s: {"TAK" if okS else "NIE"} (strumien przez sfere = pi R^2 u do 2 %)')
P(f'H1174c: {"NIE" if abs(vrel_rel - 1) > 0.05 and abs(2 * v - 1) > 0.05 else "TAK"} (spadek kulombowski daje dokladnie c?)')
open('out/ana1174.txt', 'w').write('\n'.join(OUT) + '\n')
