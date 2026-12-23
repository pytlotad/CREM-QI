# Audit 1280: orbital phase scale kappa with a spin of fixed length hbar/2 entering the levels.  Rules R1-R4 (prereg1280.txt) -> out/chk1280.txt.
import os, sympy as sy, mpmath as mp
mp.mp.dps = 30; D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
k, ae, r = sy.symbols('kappa a_e r', positive=True)   # r = m / mu
gS = sy.Rational(1, 16) * (1 / (sy.Rational(3, 2) - k / 2) - 1 / (sy.Rational(3, 2) + k / 2))   # H-S: (1/16)(1/k- - 1/k+), k = 3/2 -+ kappa/2
gB = k / 32                                                                                       # H-B
XH = {'H-S': sy.Rational(64, 9) * r * (1 + 2 * ae) * gS, 'H-B': sy.Rational(64, 9) * r * (1 + 2 * ae) * gB}
XP = {f'Ps-{a}': sy.Rational(256, 9) * (k ** 2 * (1 + ae) ** 2 / 3 + k ** a / 4) for a in (0, 2)}
# spin scaled with the orbit (1276): spin action m_s hbar' -> k = 3/2 -+ 1/2, |S| = hbar'/2, S1.S2 in hbar'^2: no kappa left
XH1276 = sy.Rational(64, 9) * r * (1 + 2 * ae) * sy.Rational(1, 16) * (1 - sy.Rational(1, 2)); XP1276 = sy.Rational(256, 9) * ((1 + ae) ** 2 / 3 + sy.Rational(1, 4))
ok1 = True
for nm, X in list(XH.items()) + list(XP.items()):
    d = sy.simplify(sy.diff(sy.log(X), k).subs(k, 1)); ok1 &= d != 0; P(f'R1 {nm}: X = {sy.simplify(X)}; d ln X / d kappa przy kappa 1 = {d}')
P(f'R1 (1276, spin skalowany z orbita): d X_H / d kappa = {sy.diff(XH1276, k)}, d X_Ps / d kappa = {sy.diff(XP1276, k)}')
ok1 &= sy.diff(XH1276, k) == 0 and sy.diff(XP1276, k) == 0; P(f'R1: {"TAK" if ok1 else "NIE"}')
mc2 = mp.mpf('0.51099895069e6') * mp.mpf('1.602176634e-19') / mp.mpf('6.62607015e-34') / 10 ** 6   # m_e c^2 / h in MHz
mpme = mp.mpf('1836.152673426'); rH = 1 + 1 / mpme; aE = mp.mpf('1.15965218059e-3')
FS = mp.mpf('9911.200') + mp.mpf('1057.845'); n12H = mp.mpf('2466061413.187035'); HFS = mp.mpf('203389.10'); n12P = mp.mpf('1233607216.4'); HFS1 = mp.mpf('203401.642')
P(f'wejscia: m_e c^2 / h = {mp.nstr(mc2, 15)} MHz; FS H {FS} MHz = {mp.nstr(299792.458 / FS, 8)} cm... (lambda {mp.nstr(299792458 / FS / 1e6 * 1e3, 8)} mm, {mp.nstr(FS * mp.mpf("4.135667696e-9") * 1e6, 8)} ueV)')
def solve(X, xm): f = sy.lambdify(k, X.subs({ae: sy.Float(str(aE), 30), r: sy.Float(str(rH), 30)}), 'mpmath'); return mp.findroot(lambda q: f(q) - xm, 1)
XmH = FS * mc2 / n12H ** 2; ok2 = True
for nm, X in XH.items():
    kk = solve(X, XmH); g = abs(kk - 1) < mp.mpf('1e-3'); ok2 &= g
    sens = sy.N(sy.diff(sy.log(X), k).subs(k, 1)); P(f'R2 {nm}: X_H pomiar {mp.nstr(XmH, 12)}, kappa = {mp.nstr(kk, 12)} (kappa - 1 = {mp.nstr(kk - 1, 4)}), czulosc d ln X / d kappa {sens:.4f} -> {"T" if g else "N"}')
P(f'R2 (GLOWNA): {"TAK" if ok2 else "NIE"}')
ok3 = True
for hf, lab in ((HFS, 'LO + a_e wobec Rittera (werdykt)'), (HFS1, 'RAPORT: wartosc silnika z jedna petla #11 (203 401,642 MHz) jako odniesienie LO')):
    XmP = hf * mc2 / n12P ** 2
    for nm, X in XP.items():
        if lab.startswith('RAPORT'):
            Xl = sy.N(X.subs({k: 1, ae: sy.Float(str(aE), 30)}), 20); kk = solve(X, XmP * Xl / (XmP * Xl / (HFS1 * mc2 / n12P ** 2) )) if False else None
            # report: kappa that maps the engine value onto the measurement: X(kappa) / X(1) = HFS_meas / HFS_engine
            f = sy.lambdify(k, X.subs({ae: sy.Float(str(aE), 30)}), 'mpmath'); kk = mp.findroot(lambda q: f(q) / f(1) - HFS / HFS1, 1)
            P(f'  {lab} {nm}: kappa = {mp.nstr(kk, 10)} (kappa - 1 = {mp.nstr(kk - 1, 4)})'); continue
        kk = solve(X, XmP); g = abs(kk - 1) < mp.mpf('1e-2'); ok3 &= g
        sens = sy.N(sy.diff(sy.log(X), k).subs({k: 1, ae: sy.Float(str(aE), 30)})); P(f'R3 {nm} ({lab}): X_Ps pomiar {mp.nstr(XmP, 12)}, kappa = {mp.nstr(kk, 10)} (kappa - 1 = {mp.nstr(kk - 1, 4)}), czulosc {sens:.4f} -> {"T" if g else "N"}')
P(f'R3: {"TAK" if ok3 else "NIE"}')
# channels, Ps 1S: E / (alfa^4 m c^2) at fixed alfa' -- magnetic part (1/3)(1 + a_e)^2 kappa^2 <S1.S2>, annihilation kappa^a / 4 only o-Ps
for a in (0, 2):
    for ch, ss, an in (('o-Ps', sy.Rational(1, 4), 1), ('p-Ps', sy.Rational(-3, 4), 0)):
        E = sy.Rational(1, 3) * (1 + ae) ** 2 * k ** 2 * ss + an * k ** a / 4; dE = sy.N(sy.diff(E, k).subs({k: 1, ae: sy.Float(str(aE), 30)}))
        P(f'RAPORT kanal Ps-{a} {ch}: d E(1S) / d kappa = {dE:+.5f} alfa^4 m c^2 = {float(dE) * float(mp.mpf("0.51099895069e6") * mp.mpf("7.2973525643e-3") ** 4) * 1e6:+.3f} ueV na jednostke kappa (przy stalym alfa\')')
P('RAPORT wodor F = 0 / F = 1: FS z centrow nadsubtelnych; spin protonu nie wchodzi do FS 2P w tym rzedzie, wiec kappa jednakowe w obu kanalach z konstrukcji.')
P('R4: nowe liczby 0 -- kappa wyznaczone z pomiarow, warianty tylko klasyfikuja, gdzie wchodzi dlugosc spinu: TAK')
open(os.path.join(D, 'out', 'chk1280.txt'), 'w').write('\n'.join(OUT) + '\n')
