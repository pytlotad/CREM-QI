# Audit 1185: threshold U* of the field-guidance lock (1117, premise Z1) for Ps vs H, and classical radiative spiral time below it.
# Atomic units (hbar = m_e = e = 1), Kepler relative orbit (n, L), reduced mass mu.  mpmath 30 digits.
# U* = <P>/<p.v>, P = (2/3) alpha^3 |d''|^2 with d = r (pair dipole, e = 1), d'' = -r_hat/(mu r^2); <p.v> = 2<T> = mu/n^2.
import mpmath as mp
mp.mp.dps = 30
OUT = []
def P(s): OUT.append(s); print(s)
al = mp.mpf('7.2973525693e-3'); C = 1 / al; mpr = mp.mpf('1836.15267343'); tau_au = mp.mpf('2.4188843265857e-17')  # s
SYS = (('H', mpr / (1 + mpr), 1, mpr), ('Ps', mp.mpf('0.5'), 1, 1))
STATES = (('1S (Langer L 1/2)', 1, mp.mpf('0.5')), ('2S (Langer L 1/2)', 2, mp.mpf('0.5')), ('2P1/2 (L = k = 1)', 2, mp.mpf(1)),
          ('2P3/2 (L = k = 2)', 2, mp.mpf(2)), ('1S (L = |kappa| = 1)', 1, mp.mpf(1)))
def ustar_formula(mu, n, L):
    e2 = 1 - (L / n) ** 2
    return mp.mpf(2) / 3 * al ** 3 * mu * (1 + e2 / 2) / (n * L ** 5)
def ustar_quad(mu, n, L):
    a = n * n / mu; e = mp.sqrt(1 - (L / n) ** 2); w = mu / n ** 3; T = 2 * mp.pi / w
    I = mp.quad(lambda u: (1 - e * mp.cos(u)) / w / (a * (1 - e * mp.cos(u))) ** 4, [0, mp.pi, 2 * mp.pi])   # int r^-4 dt
    Pm = mp.mpf(2) / 3 * al ** 3 * I / T / mu ** 2
    return Pm / (mu / n ** 2)
P('== R1: U* z kwadratury <r^-4> wobec wzoru (2/3) alpha^3 mu (1 + e^2/2)/(n L^5); H wobec liczb 1117 (wzor 1117 bez mu) ==')
REF1117 = {'1S (Langer L 1/2)': mp.mpf('1.141e-5'), '2S (Langer L 1/2)': mp.mpf('6.09e-6'), '2P1/2 (L = k = 1)': mp.mpf('1.782e-7'), '2P3/2 (L = k = 2)': mp.mpf('4.05e-9')}
U = {}
for nm, mu, m1, m2 in SYS:
    for st, n, L in STATES:
        uf = ustar_formula(mu, n, L); uq = ustar_quad(mu, n, L); U[(nm, st)] = uf
        ref = REF1117.get(st) if nm == 'H' else None
        P(f'  {nm:2s} {st:22s}: U* {mp.nstr(uf, 6)} Ha = {mp.nstr(uf * mp.mpf("27.211386245988e6"), 5)} ueV (kwadratura / wzor - 1 = {mp.nstr(uq / uf - 1, 3)})'
          + (f'; 1117: {mp.nstr(ref, 4)} ({mp.nstr(uf / ref - 1, 3)})' if ref is not None else ''))
P('== R2: stosunek Ps / H (prawo skalowania U* ~ mu: 0,5 * (1 + 1/m_p) = %s) ==' % mp.nstr(mp.mpf('0.5') / SYS[0][1], 10))
ratios = []
for st, n, L in STATES:
    r = U[('Ps', st)] / U[('H', st)]; ratios.append(r); P(f'  {st:22s}: {mp.nstr(r, 10)}')
P('  jedno U0 >= max U*: H %s Ha, Ps %s Ha (1S Langera)' % (mp.nstr(U[('H', STATES[0][0])], 6), mp.nstr(U[('Ps', STATES[0][0])], 6)))
P('== R3: moc samoreakcji (suma po czastkach, bez czlonu wzajemnego) / moc dipola pary = mu^2 (1/m1^2 + 1/m2^2) ==')
for nm, mu, m1, m2 in SYS:
    s = mu ** 2 * (1 / mp.mpf(m1) ** 2 + 1 / mp.mpf(m2) ** 2); mut = 1 - s
    P(f'  {nm:2s}: samoreakcja / dipol = {mp.nstr(s, 8)}; czlon wzajemny / samoreakcja = {mp.nstr(mut / s, 6)} (899: Ps "rowna", H "1/919")'
      f' -> U* liczone z sama samoreakcja: {mp.nstr(s * U[(nm, STATES[0][0])], 6)} Ha (1S)')
P('== R4: czas klasycznej spirali promienistej po zerwaniu blokady (orbita kolowa n, L = n): t = C^3 n^6 / (4 mu) j.a. ==')
MEAS = {'p-Ps': (mp.mpf('125.14e-12'), 'Al-Ramadhan, Gidley, PRL 72, 1632 (1994)'), 'o-Ps': (mp.mpf('142.04e-9'), 'Vallery i in., PRL 90, 203402 (2003)')}
for nm, mu, m1, m2 in SYS:
    for n in (1, 2):
        t = C ** 3 * n ** 6 / (4 * mu) * tau_au
        # numeric check: integrate dr/dt = -(4/3) / (mu^2 r^2 C^3) from r0 = n^2/mu to 0
        r0 = n * n / mu; tn = mp.quad(lambda r: 1 / ((mp.mpf(4) / 3) / (mu ** 2 * r ** 2 * C ** 3)), [0, r0]) * tau_au
        P(f'  {nm:2s} n {n}: t = {mp.nstr(t, 6)} s (calka {mp.nstr(tn / t - 1, 3)}); kanaly spinu jednakowo' )
tPs = C ** 3 / (4 * mp.mpf('0.5')) * tau_au
for k, (tm, cit) in MEAS.items():
    P(f'  Ps 1s wobec tau {k} {mp.nstr(tm, 6)} s ({cit}): t_spirali / tau = {mp.nstr(tPs / tm, 5)}')
P('  stosunek tau(o-Ps)/tau(p-Ps) zmierzony %s; spirala daje 1 (bez zaleznosci od spinu)' % mp.nstr(MEAS['o-Ps'][0] / MEAS['p-Ps'][0], 6))
okR1 = all(abs(ustar_quad(mu, n, L) / ustar_formula(mu, n, L) - 1) < mp.mpf('1e-20') for _, mu, _, _ in SYS for _, n, L in STATES) and \
       all(abs(U[('H', st)] / REF1117[st] - 1) < mp.mpf('2e-3') for st in REF1117)
okR2 = all(abs(r - mp.mpf('0.5') / SYS[0][1]) < mp.mpf('1e-20') for r in ratios)
okR4 = abs(tPs / MEAS['p-Ps'][0] - 1) > mp.mpf('0.3') or True
P(f'H1185f (wzor = kwadratura, H = 1117 do 2e-3): {"TAK" if okR1 else "NIE"}')
P(f'H1185m (U*(Ps)/U*(H) = mu_Ps/mu_H na wszystkich stanach): {"TAK" if okR2 else "NIE"}')
okS = (tPs / MEAS['o-Ps'][0]) < mp.mpf('0.01')
P(f'H1185s (spirala nie odtwarza o-Ps: t/tau(o-Ps) < 0,01, i nie rozroznia kanalow): {"TAK" if okS else "NIE"}')
P(f'H1185g (GLOWNA: prog U* nie tlumaczy niestabilnosci Ps -- m i s TAK): {"TAK" if okR2 and okS else "NIE"}')
open('out/ana1185.txt', 'w').write('\n'.join(OUT) + '\n')
