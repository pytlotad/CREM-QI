#!/usr/bin/env python3
# Audit 1047: hydrogen 3p (and 2p) lifetime.  (k) exact non-relativistic E1 rates from hydrogen radial integrals with the
# reduced mass (constants as in the engine: alpha_inv and m_p/m_e from section-1030/out/p1030_after.txt, m_e of the engine
# species); (z) z of the engine against both 3p measurements; (c) chi^2 of 1046 with the Etherton row added.  Rule: prereg1047.txt.
import math, os, sys
from mpmath import mp, mpf, quad, exp, sqrt, inf
mp.dps = 30
D = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(D, '..')
def src(path, text):
    with open(os.path.join(R, path)) as f:
        if text not in f.read(): sys.exit('SOURCE CHECK FAILED: %r not in %s' % (text, path))
    return path
src('section-1030/out/p1030_after.txt', 'alpha_inv 137.035999177'); src('section-1030/out/p1030_after.txt', 'mp_over_me 1836.152673422')
src('../../modules/particle_species.hpp', '"electron",   9.1093837139e-31')
src('../../Model.md', '**od 738: 1,59572 / 5,27013 ns**')
alpha = 1 / mpf('137.035999177'); r_pe = mpf('1836.152673422'); me = mpf('9.1093837139e-31')
c = mpf(299792458); hbar = mpf('1.054571817e-34')
mu = me / (1 + 1 / r_pe); a = hbar / (mu * c * alpha)          # reduced-mass Bohr radius
Ry = mu * c**2 * alpha**2 / 2                                     # binding unit (J)
R10 = lambda r: 2 * exp(-r)
R20 = lambda r: (1 / sqrt(2)) * (1 - r / 2) * exp(-r / 2)
R21 = lambda r: (1 / (2 * sqrt(6))) * r * exp(-r / 2)
R31 = lambda r: (8 / (27 * sqrt(6))) * r * (1 - r / 6) * exp(-r / 3)
def rate(Ru, nu, Rl, nl):                                         # p -> s: angular factor l_max/(2 l_u + 1) = 1/3
    I = quad(lambda r: Ru(r) * Rl(r) * r**3, [0, inf]) * a
    w = Ry * (mpf(1) / nl**2 - mpf(1) / nu**2) / hbar
    return 4 * alpha * w**3 * I**2 / (3 * c**2) / 3, I / a
A21, I21 = rate(R21, 2, R10, 1)
A31, I31 = rate(R31, 3, R10, 1); A32, I32 = rate(R31, 3, R20, 2)
t2 = 1 / A21 * 1e9; t3 = 1 / (A31 + A32) * 1e9
out = []; P = out.append
P('Audyt 1047 -- czas zycia 3p (i 2p) wodoru')
P('QM nierel. (masa zredukowana): calki radialne <1s|r|2p> %.10f a, <1s|r|3p> %.10f a, <2s|r|3p> %.10f a' % (I21, I31, I32))
P('  A(2p->1s) %.6e s^-1, A(3p->1s) %.6e s^-1, A(3p->2s) %.6e s^-1' % (A21, A31, A32))
P('  tau_2p %.6f ns, tau_3p %.6f ns' % (t2, t3))
e2, e3 = 1.59572, 5.27013
k2, k3 = e2 / float(t2) - 1, e3 / float(t3) - 1
P('silnik tau_2p %.5f ns (wzgl. %+.2e), tau_3p %.5f ns (wzgl. %+.2e)' % (e2, k2, e3, k3))
hk = abs(k2) < 1e-4 and abs(k3) < 1e-4
M = [('Bickel, Goodman, Phys. Rev. 148, 1 (1966)', 5.58, 0.13), ('Etherton et al., PRA 2, 2177 (1970)', 5.41, 0.18)]
z = [(e3 - v) / s for _, v, s in M]
for (cit, v, s), zz in zip(M, z): P('tau_3p wobec %s: %.2f(%.2f) ns, reszta %+.5f ns, z %+.2f' % (cit, v, s, e3 - v, zz))
mm = (M[0][1] - M[1][1]) / math.hypot(M[0][2], M[1][2])
P('zgodnosc wzajemna Bickel - Etherton: %+.2f sigma' % mm)
w = [1 / s**2 for *_, s in M]; mean = sum(wi * v for wi, (_, v, _) in zip(w, M)) / sum(w); sm = 1 / math.sqrt(sum(w))
P('(raport) srednia wazona %.3f(%.3f) ns, z silnika %+.2f; QM nierel. wobec sredniej %+.2f' % (mean, sm, (e3 - mean) / sm, (float(t3) - mean) / sm))
src('section-1046/out/ana1046.txt', 'chi^2 glowne: 63.09 / 21')
chi = 63.09 + z[1]**2
P('chi^2 glowne 1046 + wiersz Etherton: %.2f / 22 (dodane %.2f)' % (chi, z[1]**2))
src('section-1046/out/ana1046.txt', 'NASTEPNY CEL (R5): nu0 (Ps o), reszta -2.6092 MHz = z -4.28')
P('R5: tau_3p (pary zgodne, max |z| %.2f) < |z| nu0 4.28 -> cel nadal nu0' % max(abs(zz) for zz in z))
P('H1047k (|tau silnik / QM - 1| < 1e-4, 2p i 3p): %s' % ('TAK' if hk else 'NIE'))
P('H1047e (|z| wobec Ethertona < 2): %s (%+.2f)' % ('TAK' if abs(z[1]) < 2 else 'NIE', z[1]))
P('H1047m (Bickel - Etherton < 2 sigma): %s (%+.2f)' % ('TAK' if abs(mm) < 2 else 'NIE', mm))
P('H1047r (R5 nadal nu0): %s' % ('TAK' if max(abs(zz) for zz in z) < 4.28 else 'NIE'))
P('linia 3p -> 1s (Ly beta) i 3p -> 2s (H alfa) -- czestosci z poziomow Bohra masy zredukowanej:')
for lab, nu, nl in (('Ly beta', 3, 1), ('H alfa', 3, 2), ('Ly alfa', 2, 1)):
    f = Ry * (mpf(1) / nl**2 - mpf(1) / nu**2) / (2 * mp.pi * hbar) / 1e6
    P('  %-8s %.4f MHz = %.4f nm = %.6f eV' % (lab, f, float(c / (f * 1e6) * 1e9), float(f * 1e6 * 4.135667696e-15)))
txt = '\n'.join(out) + '\n'; open(os.path.join(D, 'out', 'ana1047.txt'), 'w').write(txt); print(txt)
