#!/usr/bin/env python3
# Audit 1031 Q3: leading-order 1S hyperfine of positronium with the Dirac orientation of the positron moment (mu parallel to S)
# and with Rivas's (physics/0312107, sec. 10: particle and antiparticle with the same relative orientation, i.e. positron mu
# antiparallel to S like the electron).  nu = (a^4 m c^2 / h) [c_mag + 1/4]; c_mag = +1/3 (Dirac) or -1/3 (Rivas); 1/4 virtual
# annihilation (triplet only, independent of the moments).  Constants as in the engine (section-1030/out/p1030_after.txt).
import os
D = os.path.dirname(os.path.abspath(__file__))
P30 = os.path.join(D, '..', 'section-1030', 'out', 'p1030_after.txt')
k = {l.split()[0]: float(l.split()[1]) for l in open(P30)}
a = 1 / k['alpha_inv']; mc2 = k['me_c2_MHz'] * 1e-3            # GHz
H_UEV = 4.135667696                                              # ueV per GHz
C = 299792458.0
MEAS = [('Ritter i in., PRA 30, 1331 (1984)', 203.38910, 0.00074), ('Ishida i in., PLB 734, 338 (2014)', 203.3942, 0.0021)]
out = []
def P(s): out.append(s); print(s)
P('Audyt 1031 Q3 -- HFS 1S pozytonium, rzad wiodacy, orientacja momentu pozytonu')
P('a^4 m c^2 / h = %.6f GHz' % (a**4 * mc2))
res = {}
for lab, cm in (('Dirac (mu_e+ || S)', 1 / 3), ('Rivas (mu_e+ anty || S, jak e-)', -1 / 3)):
    nu = a**4 * mc2 * (cm + 0.25); res[lab] = nu
    P('%-34s nu = %+.6f GHz = %.4f mm = %+.4f ueV (o-Ps %s p-Ps)' % (lab, nu, C / abs(nu) * 1e-6, nu * H_UEV, 'nad' if nu > 0 else 'POD'))
    for name, m, s in MEAS:
        P('    wobec %.5f(%g) GHz [%s]: nu/pomiar - 1 = %+.4e' % (m, s, name, nu / m - 1))
d, r = res['Dirac (mu_e+ || S)'], res['Rivas (mu_e+ anty || S, jak e-)']
okD = all(abs(d / m - 1) < 0.01 for _, m, _ in MEAS); exR = all(abs(r / m - 1) > 0.05 for _, m, _ in MEAS)
P('Regula: Dirac |nu/pomiar - 1| < 0,01 -> %s; Rivas |nu/pomiar - 1| > 0,05 (wykluczony) -> %s' % ('TAK' if okD else 'NIE', 'TAK' if exR else 'NIE'))
P('Rivas: zmiana znaku czesci magnetycznej, -1/12 zamiast 7/12; modul 7 razy mniejszy, tryplet ponizej singletu.')
open(os.path.join(D, 'out', 'ana1031.txt'), 'w').write('\n'.join(out) + '\n')
