#!/usr/bin/env python3
# Audit 1049: hydrogen 3s, 3d, 4s, 4d lifetimes (and 4p, second measurement).  (q) exact non-relativistic E1 rates of all channels
# nl -> n'(l+-1), n' < n, with the reduced mass (constants as ana1047/1048); engine tau = time of the first photon in the p585 probe
# (out/H*.err, CREM_LEDGER t); 4p from section-1048; (c) control against 738; (e) z against Goodman and Donahue 1966; (r) chi^2.
# Rule: prereg1049.txt.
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
src('section-738/out/probes/new/H3s.err', 'CREM_LEDGER t 1.583543679e-07'); src('section-738/out/probes/new/H3d.err', 'CREM_LEDGER t 1.546715407e-08')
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
def tauQM(n, l):
    ch = [(k, ll) for k in range(1, n) for ll in (l - 1, l + 1) if 0 <= ll < k]
    A = [(k, ll, rate(n, l, k, ll)) for k, ll in ch]
    return 1e9 / sum(x for *_, x in A), A
t3p, _ = tauQM(3, 1); t4p, _ = tauQM(4, 1)
assert abs(t3p - mpf('5.271453')) < 5e-7 and abs(t4p - mpf('12.305062')) < 5e-7, (t3p, t4p)
out = []; P = out.append
P('Audyt 1049 -- czasy zycia 3s, 3d, 4s, 4d (i 4p) wodoru')
P('kontrola: tau_3p %.6f, tau_4p %.6f ns = ana1047 / ana1048' % (t3p, t4p))
L = 'spdf'
Q = {}
for n, l in ((3, 0), (3, 2), (4, 0), (4, 2)):
    t, A = tauQM(n, l); Q[(n, l)] = float(t)
    P('%d%s: ' % (n, L[l]) + ', '.join('A(->%d%s) %.5e' % (k, L[ll], x) for k, ll, x in A) + ' s^-1; tau QM %.6f ns' % t)
Q[(4, 1)] = float(t4p)
def first_t(f):
    with open(f) as g:
        for line in g:
            m = re.match(r'CREM_LEDGER t (\S+)', line)
            if m: return float(m.group(1)) * 1e9
    sys.exit('no photon in ' + f)
E = {(3, 0): first_t(os.path.join(D, 'out', 'H3s.err')), (3, 2): first_t(os.path.join(D, 'out', 'H3d.err')),
     (4, 0): first_t(os.path.join(D, 'out', 'H4s.err')), (4, 2): first_t(os.path.join(D, 'out', 'H4d.err')),
     (4, 1): first_t(os.path.join(R, 'section-1048', 'out', 'H4p.err'))}
cc = {(3, 0): E[(3, 0)] / 158.3543679 - 1, (3, 2): E[(3, 2)] / 15.46715407 - 1}
P('silnik HEAD: ' + ', '.join('tau_%d%s %.6f ns' % (n, L[l], E[(n, l)]) for n, l in sorted(E)))
P('kontrola wobec 738: 3s %+.1e, 3d %+.1e' % (cc[(3, 0)], cc[(3, 2)]))
k = {s: E[s] / Q[s] - 1 for s in E}
P('silnik / QM - 1: ' + ', '.join('%d%s %+.2e' % (n, L[l], k[(n, l)]) for n, l in sorted(k)))
M = {(3, 0): (135., 14.), (3, 2): (16.1, 0.6), (4, 0): (186., 27.), (4, 1): (14.6, 2.5), (4, 2): (37.7, 5.5)}
z = {}
for s in sorted(M):
    v, sg = M[s]; z[s] = (E[s] - v) / sg
    P('tau_%d%s wobec Goodman, Donahue, Phys. Rev. 141, 1 (1966): %.1f(%.1f) ns, silnik %+.2f sigma, QM %+.2f sigma, pomiar/QM %.3f'
      % (s[0], L[s[1]], v, sg, z[s], (Q[s] - v) / sg, v / Q[s]))
m4p = (14.6 - 11.25) / math.hypot(2.5, 0.78)
P('4p: Goodman-Donahue wobec Ethertona i in. 1970 (11.25(78)): %+.2f sigma' % m4p)
src('section-1048/out/ana1048.txt', 'chi^2 glowne 1047 + wiersze 4p, 5p: 65.90 / 24')
add = sum(zz**2 for zz in z.values())
P('chi^2 glowne 1048 + 5 wierszy: %.2f / 29 (dodane %.2f)' % (65.90 + add, add))
P('H1049c (3s, 3d HEAD = 738 do 1e-5): %s' % ('TAK' if all(abs(x) < 1e-5 for x in cc.values()) else 'NIE'))
P('H1049q (|silnik/QM - 1| < 1e-3: 3s, 3d, 4s, 4d): %s' % ('TAK' if all(abs(k[s]) < 1e-3 for s in ((3, 0), (3, 2), (4, 0), (4, 2))) else 'NIE'))
P('H1049e (|z| < 2 dla 3s, 3d, 4s, 4p, 4d): %s (max |z| %.2f)' % ('TAK' if all(abs(x) < 2 for x in z.values()) else 'NIE', max(abs(x) for x in z.values())))
P('H1049r (R5 nadal nu0, |z| < 4.28): %s' % ('TAK' if max(abs(x) for x in z.values()) < 4.28 else 'NIE'))
P('linie (poziomy Bohra masy zredukowanej):')
for lab, nu, nl in (('H alfa', 3, 2), ('H beta', 4, 2), ('Pa alfa', 4, 3), ('Ly gamma', 4, 1)):
    f = Ry * (mpf(1) / nl**2 - mpf(1) / nu**2) / (2 * mp.pi * hbar) / 1e6
    P('  %-8s %.4f MHz = %.4f nm = %.6f eV' % (lab, f, float(c / (f * 1e6) * 1e9), float(f * 1e6 * 4.135667696e-15)))
txt = '\n'.join(out) + '\n'; open(os.path.join(D, 'out', 'ana1049.txt'), 'w').write(txt); print(txt)
