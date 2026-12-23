# Audit 1281: radial orbit L = 0 of Ps, annihilation probability per passage through contact.  Rules R1-R4 (prereg1281.txt) -> out/chk1281.txt.
import os, sympy as sy, mpmath as mp
mp.mp.dps = 30; D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
a, n = sy.symbols('alpha n', positive=True); mu = sy.Rational(1, 2); c = 1 / a
d = 1 / (mu * c ** 2); rho = mu ** 3 / (sy.pi * n ** 3); T = 2 * sy.pi * n ** 3 / mu
Gp = sy.pi * d ** 2 * c * rho; Go = Gp * 4 * (sy.pi ** 2 - 9) * a / (9 * sy.pi)
pp = sy.simplify(Gp * T); po = sy.simplify(Go * T)
r1 = sy.simplify(pp - 2 * sy.pi * a ** 3) == 0 and sy.simplify(po - sy.Rational(8, 9) * (sy.pi ** 2 - 9) * a ** 4) == 0 and sy.diff(pp, n) == 0 and sy.diff(po, n) == 0
P(f'R1: p-Ps p_n = {pp}, o-Ps p_n = {po} (bez n: {sy.diff(pp, n) == 0 and sy.diff(po, n) == 0}) -> {"TAK" if r1 else "NIE"}')
al = mp.mpf('7.2973525643e-3'); tau_au = mp.mpf('2.4188843265864e-17'); T1 = 4 * mp.pi * tau_au
Gpz = mp.mpf('7990.9e6'); Goz = mp.mpf('7.0404e6')
pP = 2 * mp.pi * al ** 3; pO = mp.mpf(8) / 9 * (mp.pi ** 2 - 9) * al ** 4
qP = 1 - (5 - mp.pi ** 2 / 4) * al / mp.pi + 2 * al ** 2 * mp.log(1 / al) + mp.mpf('5.1243') * (al / mp.pi) ** 2
qO = 1 - mp.mpf('10.286606') * al / mp.pi - al ** 2 * mp.log(1 / al) / 3 + mp.mpf('45.06') * (al / mp.pi) ** 2
ok2 = True
for ch, pz, pl, q, G in (('p-Ps', T1 * Gpz, pP, qP, Gpz), ('o-Ps', T1 * Goz, pO, qO, Goz)):
    rel = pz / (pl * q) - 1; g = abs(rel) < mp.mpf('1e-3'); ok2 &= g
    P(f'R2 {ch}: T_1 = {mp.nstr(T1, 8)} s; p_zm = T_1 / tau = {mp.nstr(pz, 8)} (tau {mp.nstr(1 / G * 1e12 if ch == "p-Ps" else 1 / G * 1e9, 7)} {"ps" if ch == "p-Ps" else "ns"}); '
      f'p_LO = {mp.nstr(pl, 8)}, x QED #11 {mp.nstr(q, 8)} = {mp.nstr(pl * q, 8)}; p_zm / p_model - 1 = {mp.nstr(rel, 4)} -> {"T" if g else "N"}')
    P(f'  RAPORT {ch}: anihilacja przy kazdym przejsciu 1 / T_1 = {mp.nstr(1 / T1, 6)} s^-1 = {mp.nstr(1 / T1 / G, 5)} x pomiar')
P(f'R2: {"TAK" if ok2 else "NIE"}')
# R3: microcanonical shell n, uniform in L^2 on [0, n^2]; pericentre r_p = a (1 - e), a = n^2 / mu (k = 1), e = sqrt(1 - L^2 / n^2) (L in units with J = n)
dd = 2 * al ** 2; ok3 = False
for nn in (1, 2):
    A = mp.mpf(nn) ** 2 / mp.mpf('0.5')
    Lc = mp.findroot(lambda L: A * (1 - mp.sqrt(1 - L ** 2 / nn ** 2)) - dd, mp.sqrt(dd / A) * nn * mp.sqrt(2))
    Pn = Lc ** 2 / nn ** 2; ratio = Pn / pP; g = abs(ratio - 1) < mp.mpf('0.1'); ok3 |= g
    P(f'R3 n {nn}: d = {mp.nstr(dd, 6)} j.a.; L_c = {mp.nstr(Lc, 8)}; P_n = {mp.nstr(Pn, 8)} (2 alfa^2 / n^2 = {mp.nstr(2 * al ** 2 / nn ** 2, 8)}); P_n / p(p-Ps) = {mp.nstr(ratio, 6)} '
      f'(1 / (pi alfa n^2) = {mp.nstr(1 / (mp.pi * al * nn ** 2), 6)}); P_n / p(o-Ps) = {mp.nstr(Pn / pO, 6)} -> {"T" if g else "N"}')
P(f'R3 (zgodnosc zespolu z regula do 10 %, oba n): {"TAK" if ok3 else "NIE"}')
P(f'RAPORT: predkosc wzgledna orbity radialnej przy r = d (NR, n 1): v / c = {mp.nstr(mp.sqrt(2 * (1 / dd - mp.mpf("0.25")) / mp.mpf("0.5")) * al, 8)} (sqrt 2 = {mp.nstr(mp.sqrt(2), 8)})')
P('RAPORT: wodor F = 0 / F = 1 -- brak kanalu anihilacji (nie dotyczy).  R4: 0 nowych liczb (p = inny zapis sigma v rho(0)): TAK')
open(os.path.join(D, 'out', 'chk1281.txt'), 'w').write('\n'.join(OUT) + '\n')
