#!/usr/bin/env python3
# Audit 1048: hydrogen 4p and 5p lifetimes.  (q) exact non-relativistic E1 rates of all np -> n's, n'd channels (n' < n) from
# hydrogen radial functions with the reduced mass (constants as ana1047); engine tau = time of the first photon in the p585 probe
# (out/H4p.err, out/H5p.err, CREM_LEDGER t); (c) control against 738; (e) z against Etherton et al. 1970; (r) chi^2 of 1047 + two
# rows.  Rule: prereg1048.txt.
import math, os, sys, re
from mpmath import mp, mpf, quad, exp, sqrt, inf, laguerre, factorial
mp.dps = 30
D = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(D, '..')
def src(path, text):
    with open(os.path.join(R, path)) as f:
        if text not in f.read(): sys.exit('SOURCE CHECK FAILED: %r not in %s' % (text, path))
    return path
src('section-1030/out/p1030_after.txt', 'alpha_inv 137.035999177'); src('section-1030/out/p1030_after.txt', 'mp_over_me 1836.152673422')
src('../../modules/particle_species.hpp', '"electron",   9.1093837139e-31')
src('section-738/out/probes/new/H4p.err', 'CREM_LEDGER t 1.230223167e-08')
alpha = 1 / mpf('137.035999177'); r_pe = mpf('1836.152673422'); me = mpf('9.1093837139e-31')
c = mpf(299792458); hbar = mpf('1.054571817e-34')
mu = me / (1 + 1 / r_pe); a = hbar / (mu * c * alpha); Ry = mu * c**2 * alpha**2 / 2
def Rnl(n, l):
    N = sqrt((mpf(2) / n)**3 * factorial(n - l - 1) / (2 * n * factorial(n + l)))
    return lambda r: N * (2 * r / n)**l * exp(-r / n) * laguerre(n - l - 1, 2 * l + 1, 2 * r / n)
def rate(nu, lu, nl, ll):
    I = quad(lambda r: Rnl(nu, lu)(r) * Rnl(nl, ll)(r) * r**3, [0, 10 * nu, inf]) * a
    w = Ry * (mpf(1) / nl**2 - mpf(1) / nu**2) / hbar
    return 4 * alpha * w**3 * I**2 / (3 * c**2) * max(lu, ll) / (2 * lu + 1)
# check normalisation and the 1047 numbers
for n, l in ((4, 1), (5, 1), (3, 2)):
    nn = quad(lambda r: Rnl(n, l)(r)**2 * r**2, [0, 10 * n, inf])
    assert abs(nn - 1) < 1e-20, (n, l, nn)
tau3 = 1e9 / (rate(3, 1, 1, 0) + rate(3, 1, 2, 0)); assert abs(tau3 - mpf('5.271453')) < 5e-7, tau3
out = []; P = out.append
P('Audyt 1048 -- czasy zycia 4p i 5p wodoru')
P('kontrola: normalizacja R_41, R_51, R_32 do 1e-20; tau_3p %.6f ns = ana1047' % tau3)
tQ = {}
for n in (4, 5):
    ch = [(k, 0) for k in range(1, n)] + [(k, 2) for k in range(3, n)]
    A = [(k, l, rate(n, 1, k, l)) for k, l in ch]; S = sum(x for *_, x in A); tQ[n] = 1e9 / S
    P('%dp: ' % n + ', '.join('A(->%d%s) %.5e' % (k, 'sd'[l // 2], x) for k, l, x in A) + ' s^-1')
    P('    tau_%dp QM %.6f ns; rozgalezienie do 1s %.4f' % (n, tQ[n], A[0][2] / S))
def first_t(f):
    with open(os.path.join(D, 'out', f)) as g:
        for line in g:
            m = re.match(r'CREM_LEDGER t (\S+)', line)
            if m: return float(m.group(1)) * 1e9
    sys.exit('no photon in ' + f)
E = {4: first_t('H4p.err'), 5: first_t('H5p.err')}
c4 = E[4] / 12.30223167 - 1
P('silnik HEAD: tau_4p %.6f ns (738: 12.302232; wzgl. %+.1e), tau_5p %.6f ns' % (E[4], c4, E[5]))
k = {n: E[n] / float(tQ[n]) - 1 for n in (4, 5)}
P('silnik / QM - 1: 4p %+.2e, 5p %+.2e' % (k[4], k[5]))
M = {4: (11.25, 0.78), 5: (21.9, 3.0)}
z = {}; zq = {}
for n in (4, 5):
    v, s = M[n]; z[n] = (E[n] - v) / s; zq[n] = (float(tQ[n]) - v) / s
    P('tau_%dp wobec Etherton et al., PRA 2, 2177 (1970): %.2f(%.2f) ns, reszta %+.4f ns, z silnika %+.2f, z QM %+.2f, pomiar/QM %.3f'
      % (n, v, s, E[n] - v, z[n], zq[n], v / float(tQ[n])))
src('section-1047/out/ana1047.txt', 'chi^2 glowne 1046 + wiersz Etherton: 63.69 / 22')
chi = 63.69 + z[4]**2 + z[5]**2
P('chi^2 glowne 1047 + wiersze 4p, 5p: %.2f / 24 (dodane %.2f)' % (chi, z[4]**2 + z[5]**2))
P('H1048c (4p HEAD = 738 do 1e-5): %s (%+.1e)' % ('TAK' if abs(c4) < 1e-5 else 'NIE', c4))
P('H1048q (|silnik/QM - 1| < 5e-4, 4p i 5p): %s' % ('TAK' if all(abs(k[n]) < 5e-4 for n in (4, 5)) else 'NIE'))
P('H1048e (|z| wobec Ethertona < 2, 4p i 5p): %s (%+.2f / %+.2f)' % ('TAK' if all(abs(z[n]) < 2 for n in (4, 5)) else 'NIE', z[4], z[5]))
P('H1048r (R5 nadal nu0, |z| < 4.28): %s' % ('TAK' if max(abs(z[4]), abs(z[5])) < 4.28 else 'NIE'))
P('linie (poziomy Bohra masy zredukowanej):')
for lab, nu, nl in (('Ly gamma', 4, 1), ('H beta', 4, 2), ('Pa alfa', 4, 3), ('Ly delta', 5, 1), ('H gamma', 5, 2), ('Pa beta', 5, 3), ('Br alfa', 5, 4)):
    f = Ry * (mpf(1) / nl**2 - mpf(1) / nu**2) / (2 * mp.pi * hbar) / 1e6
    P('  %-8s %.4f MHz = %.4f nm = %.6f eV' % (lab, f, float(c / (f * 1e6) * 1e9), float(f * 1e6 * 4.135667696e-15)))
txt = '\n'.join(out) + '\n'; open(os.path.join(D, 'out', 'ana1048.txt'), 'w').write(txt); print(txt)
