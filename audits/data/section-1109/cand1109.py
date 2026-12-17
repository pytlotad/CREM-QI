# Audit 1109: candidates for BETA from quantities the model already has, and the 2P line for each (settled-state model of 1107, U0 2e-7 Ha, W 0.25, GAM 1 / (2 tau), V_psi included).
# F=<compiled force1107.cpp> python3 -B cand1109.py
import os, math
from scipy.special import ellipe
D = os.path.dirname(os.path.abspath(__file__)); p = os.path.join(D, '..', 'section-1107', 'ana1107.py'); src = open(p).read(); __file__ = p; exec(src[:src.index('X = {}')])
W_ = .25; a, e = 4 / mu, math.sqrt(3) / 2; b = a * math.sqrt(1 - e * e); ell = 4 * a * float(ellipe(e * e)); Tn = 16 * math.pi / mu; A = 1 / 137.035999177
def dev(be, U):
    os.environ['BETA'] = repr(be); L = 1.
    for g in (1e-5, 1e-6, 1e-7, GA): r = lk(U, g, W_, L); L = 1 + r['L'] if r else L
    if not r: return None
    V = -HA * U * (r['c'][0] - 1); return r['ok'], r['L'], r['dev'], V
C = [('0 (brak nadpisywania)', 0.), ('GAM T (ta sama strata co zanik w czasie)', GA * Tn), ('alpha^2 / n^2 = <v^2> / c^2', A * A / 4), ('alpha^2', A * A), ('W^2 / (a b pi) (kwadrat jadra / pole elipsy)', W_ ** 2 / (math.pi * a * b)), ('alpha', A), ('W / obwod elipsy', W_ / ell)]
for nm, be in C:
    r = dev(be, 2e-7); pr(f'{nm}: BETA {be:.2e} | ' + ('brak wyniku' if not r else ('' if r[0] else 'L poza bramka 1e-5; ') + f'L - 1 {r[1]:+.2e} linia {r[2] + r[3]:+.4f} MHz = {(r[2] + r[3]) * 4.135667696e-3:+.1e} ueV -> ' + ('w progu' if r[0] and abs(r[2] + r[3]) <= .015 else 'ODPADA')))
d0 = dev(0., 2e-7)[2]; X = [(be, dev(be, 2e-7)[2] - d0) for be in (2e-4, 4e-4, 8e-4, 1.6e-3, 3.2e-3)]; pr('przyrost linii mech wobec BETA 0: ' + ', '.join(f'{be:.1e}: {d:+.2e}' for be, d in X)); pr('wykladniki miedzy kolejnymi: ' + ' '.join(f'{math.log(X[i + 1][1] / X[i][1]) / math.log(2):.2f}' for i in range(4)))
for be in (0., 2e-4, 8e-4): r = dev(be, 2e-6); pr(f'punkt ustalony przy U0 biegow 2e-6, BETA {be:.0e}: L - 1 {r[1]:+.2e}')
