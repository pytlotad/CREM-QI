# Audit 1184: can the prototype's per-passage contact weight 2 mu^2 (955; identity with Fermi, 1179) follow from classical two-body
# dynamics near r = 0 without a coefficient taken from a known result, equally on L = 1/2 (Langer) and L = 1 (|kappa|) orbits?
# Atomic units (hbar = m_e = e = 1), nonrelativistic Kepler orbit of the relative motion, reduced mass mu.  mpmath, 30 digits.
import mpmath as mp
mp.mp.dps = 30
OUT = []
def P(s): OUT.append(s); print(s)
al = mp.mpf('7.2973525693e-3'); mp_ = mp.mpf('1836.15267343')
SYS = (('H', mp_ / (1 + mp_)), ('Ps', mp.mpf('0.5')))
ORB = ((1, mp.mpf('0.5')), (1, mp.mpf(1)), (2, mp.mpf('0.5')), (2, mp.mpf(1)))   # (n, L): Langer 1s/2s and |kappa| = 1 S orbits
def qm(mu, n): return mu ** 3 / (mp.pi * n ** 3)                                  # |psi_ns(0)|^2 (measured-equivalent reference: QM exact)
def orbit(mu, n, L):
    a = n * n / mu; e = mp.sqrt(1 - (L / n) ** 2); w = mu / n ** 3; T = 2 * mp.pi / w
    return a, e, T
def t_of_u(a, e, w, u): return (u - e * mp.sin(u)) / w                            # Kepler: time from pericentre vs eccentric anomaly
def r_of_u(a, e, u): return a * (1 - e * mp.cos(u))
P('== C1: Quigg-Rosner na orbicie: (mu/2pi) <dV/dr>, <dV/dr> = (1/T) int dt / r^2 (kwadratura po anomalii mimosrodowej) ==')
res = {}
for nm, mu in SYS:
    for n, L in ORB:
        a, e, T = orbit(mu, n, L); w = 2 * mp.pi / T
        I = mp.quad(lambda u: (1 - e * mp.cos(u)) / w / r_of_u(a, e, u) ** 2, [0, mp.pi, 2 * mp.pi])   # int dt/r^2 over one period
        dens = mu / (2 * mp.pi) * I / T
        per_pass = mu / (2 * mp.pi) * I                      # weight per pericentre passage
        res[(nm, n, L, 'C1')] = dens / qm(mu, n)
        P(f'  {nm:2s} n {n} L {mp.nstr(L, 2):4s}: int dt/r^2 = {mp.nstr(I, 12)} (2 pi mu/L = {mp.nstr(2 * mp.pi * mu / L, 12)}); waga na przejscie {mp.nstr(per_pass, 10)}'
          f' = mu^2/L {mp.nstr(mu * mu / L, 10)} (prototyp 2 mu^2 = {mp.nstr(2 * mu * mu, 10)}); gestosc / QM = {mp.nstr(dens / qm(mu, n), 12)}')
P('== C2: czas przebywania w kuli R na okres / objetosc kuli; R = r* = hbar/(2 m c) = alpha/2 i R = r_e = alpha^2 (wzgledem elektronu) ==')
for nm, mu in SYS:
    for n, L in ORB:
        a, e, T = orbit(mu, n, L); w = 2 * mp.pi / T; rp = a * (1 - e)
        for Rn, R in (('r*', al / 2), ('r_e', al * al)):
            if R <= rp: frac = mp.mpf(0)
            elif e == 0: frac = mp.mpf(1)
            else:
                u0 = mp.acos((1 - R / a) / e); frac = 2 * t_of_u(a, e, w, u0) / T
            dens = frac / (4 * mp.pi * R ** 3 / 3); res[(nm, n, L, 'C2' + Rn)] = dens / qm(mu, n)
            P(f'  {nm:2s} n {n} L {mp.nstr(L, 2):4s} r_p {mp.nstr(rp, 6)}: R = {Rn} {mp.nstr(R, 4)} -> gestosc / QM = {mp.nstr(dens / qm(mu, n), 6)}')
        # radius that would match QM (one per orbit): solve frac(R)/V(R) = qm
        f = lambda R: (2 * t_of_u(a, e, w, mp.acos((1 - R / a) / e)) / T) / (4 * mp.pi * R ** 3 / 3) - qm(mu, n)
        lo = rp * (1 + mp.mpf('1e-12')); hi = 2 * a * (1 + e)
        if e == 0: P('      orbita kolowa: kula R < r daje 0, R > r daje 1/V(R) -- brak punktu niezaleznego od R'); continue
        try: Rm = mp.findroot(f, (lo * 1.5, hi * 0.5), solver='anderson')
        except Exception: Rm = mp.nan
        P(f'      promien R, przy ktorym C2 = QM: {mp.nstr(Rm, 6)} (w a_0/mu: {mp.nstr(Rm * mu, 6)})')
P('== C3: zespol mikrokanoniczny powloki n (wszystkie L): gestosc klasyczna rho(r) = mu^2 p(r) / (2 pi^2 n^5) wobec QM sredniej powloki mu^3/(pi n^5) ==')
for nm, mu in SYS:
    for n in (1, 2, 3):
        E = -mu / (2 * n * n)
        rc = mp.findroot(lambda r: mu * mu * mp.sqrt(2 * mu * (E + 1 / r)) / (2 * mp.pi ** 2 * n ** 5) - mu ** 3 / (mp.pi * n ** 5), mp.mpf('0.05') / mu)
        P(f'  {nm:2s} n {n}: rho_cl = QM przy r_c = {mp.nstr(rc, 8)} = {mp.nstr(rc * mu, 8)} a_0/mu (1/(2 pi^2) = {mp.nstr(1 / (2 * mp.pi ** 2), 8)}); r* = {mp.nstr(al / 2, 4)}')
P('== C4: Quigg-Rosner przy L - m_s = l + 1/2 na orbicie L = |kappa| = 1 (m_s = +1/2) -- tozsamosc 1138 ==')
for nm, mu in SYS:
    for n in (1, 2):
        P(f'  {nm:2s} n {n}: L - m_s = 1/2 -> gestosc / QM = {mp.nstr(mu ** 3 / (2 * mp.pi * n ** 3 * mp.mpf("0.5")) / qm(mu, n), 12)} (orbita niesiona L = 1, srednia przy L = 1/2)')
P('== bramka H1184g: kandydat bez wspolczynnika z wyniku daje gestosc 1s i 2s (H, Ps) do 1e-3 na L = 1/2 I na L = 1 ==')
ok = {}
for c in ('C1', 'C2r*', 'C2r_e'):
    ok[c] = all(abs(res[(nm, n, L, c)] - 1) <= mp.mpf('1e-3') for nm, _ in SYS for n, L in ORB)
    P(f'  {c}: {"TAK" if ok[c] else "NIE"}')
P('  C3: zespol, nie orbita; r_c dobrane tak, by trafic w wynik (wspolczynnik z wyniku -- import wg 991): poza bramka')
P('  C4: wymaga sredniej przy L Langera, nie przy L niesionym -- tozsamosc 1138: poza bramka')
P(f'H1184i (identyfikacja wagi prototypu): waga 2 mu^2 = mu^2/L przy L = 1/2: {"TAK" if all(abs(res[(nm, n, mp.mpf("0.5"), "C1")] - 1) <= mp.mpf("1e-20") for nm, _ in SYS for n in (1, 2)) else "NIE"}')
P(f'H1184g: {"TAK" if any(ok.values()) else "NIE"}')
P('== skutki gestosci C1 na L = 1 (x 1/2) kanalami: H 1S F=1 - F=0, p-Ps i o-Ps (te same dla obu kanalow spinu) ==')
P('  H 1S: F=1 +1/4 E_F/2, F=0 -3/4 E_F/2 -> odstep ok. 710 MHz wobec 1420,405752 MHz (Hellwig 1970)')
P('  Ps 1S: kontakt i wirtualna anihilacja x 1/2 -> ok. 101,7 GHz (1138) wobec 203,38910(74) GHz (Ritter 1984); tau p-Ps ok. 250 ps wobec 125,14 ps')
P('  (Al-Ramadhan, Gidley 1994), tau o-Ps ok. 284 ns wobec 142,04 ns (Vallery i in. 2003); stosunek o/p bez zmian (epsilon_OP, #11)')
open('out/ana1184.txt', 'w').write('\n'.join(OUT) + '\n')
