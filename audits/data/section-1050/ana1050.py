#!/usr/bin/env python3
# Audit 1050 (t, s, m): the geometric annihilation rule sigma v = pi (2 r_e)^2 c in exact arithmetic.  (t) p-Ps 1S leading order
# Gamma = sigma v |psi(0)|^2, |psi(0)|^2 = 1/(pi (2 a_0)^3), against alpha^5 m c^2/(2 hbar); (s) spin average (singlet weight 1/4)
# = pi r_e^2 c; (m) engine tau p-Ps (unchanged bits, chk1050) against Al-Ramadhan and Gidley 1994 as in ana1046.
# Rule: prereg1050.txt.
import os, sys
from mpmath import mp, mpf, pi
mp.dps = 40
D = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(D, '..')
def src(path, text):
    with open(os.path.join(R, path)) as f:
        if text not in f.read(): sys.exit('SOURCE CHECK FAILED: %r not in %s' % (text, path))
src('section-1030/out/p1030_after.txt', 'alpha_inv 137.035999177')
src('section-1050/out/chk1050.txt', 'H1050b (bit identity): TAK')
src('section-1046/out/ana1046.txt', 'tau_pPs     Ps p         125.1610000000       125.1423494(0.027)')
alpha = 1 / mpf('137.035999177'); me = mpf('9.1093837139e-31'); c = mpf(299792458); hbar = mpf('1.054571817e-34')
lamC = hbar / (me * c); r_e = alpha * lamC; a0 = lamC / alpha        # infinite-mass Bohr radius; Ps radius 2 a0
sv_rule = pi * (2 * r_e)**2 * c
psi0 = 1 / (pi * (2 * a0)**3)
G = sv_rule * psi0; G_ref = alpha**5 * me * c**2 / (2 * hbar)
out = []; P = out.append
P('Audyt 1050 -- regula geometryczna anihilacji')
P('r_e %.12e m, d = 2 r_e %.12e m, sigma v = pi d^2 c %.15e m^3/s (4 pi r_e^2 c %.15e)' % (r_e, 2 * r_e, sv_rule, 4 * pi * r_e**2 * c))
P('Gamma_LO p-Ps 1S = %.15e s^-1, alfa^5 m c^2/(2 hbar) = %.15e s^-1, wzgl. %.1e' % (G, G_ref, G / G_ref - 1))
P('tau_LO = %.6f ps (2 gamma, rzad wiodacy; poprawki alfa/pi -- import -- daja silnikowe 125,161 ps)' % (1e12 / G))
avg = sv_rule / 4
P('srednia po spinach (singlet 1/4): %.15e = pi r_e^2 c %.15e, wzgl. %.1e' % (avg, pi * r_e**2 * c, avg / (pi * r_e**2 * c) - 1))
for lab, m in (('mu+mu-', mpf('1.883531627e-28')),):
    rm = r_e * me / m
    P('raport (bez pomiaru): %s d = %.6e m, tau_LO p-stanu 1S = %.6f ps (skala 1/m)' % (lab, 2 * rm, 1e12 * 2 * hbar / (alpha**5 * m * c**2)))
tp = 1e6 / 7990.9; sp = tp * 1.7 / 7990.9                         # ps, as ana1046 (tau_from_rate)
src('section-1046/ana1046.py', 'tau_from_rate(7990.9, 1.7)')
z = (125.161 - tp) / sp
P('tau p-Ps silnika 125,161 ps (bity bez zmian) wobec %.7f(%.4f) ps = 1/7990,9(1,7) us^-1 (Al-Ramadhan, Gidley, PRL 72, 1632 (1994)): z %+.2f' % (tp, sp, z))
P('H1050t (|Gamma / ref - 1| < 1e-25): %s' % ('TAK' if abs(G / G_ref - 1) < mpf('1e-25') else 'NIE'))
P('H1050s (srednia po spinach = pi r_e^2 c): %s' % ('TAK' if abs(avg / (pi * r_e**2 * c) - 1) < mpf('1e-30') else 'NIE'))
P('H1050m (|z| < 2): %s (%+.2f)' % ('TAK' if abs(z) < 2 else 'NIE', z))
txt = '\n'.join(out) + '\n'; open(os.path.join(D, 'out', 'ana1050.txt'), 'w').write(txt); print(txt)
