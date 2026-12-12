#!/usr/bin/env python3
# Audit 1029: anomalous part of the Sommerfeld spin-orbit with (m_r/m)^2 (hydrogen).  Reads the probe p1029 before / after /
# with CREM_H_ANOM_X1=1 and evaluates the prereg hypotheses H1029a, g (b, c, v from the regression and validation files).
import os
D = os.path.dirname(os.path.abspath(__file__))
def rd(f):
    o = {}
    for line in open(os.path.join(D, 'out', f)):
        k, v = line.split(); o[k] = float(v)
    return o
B, A, V = rd('p1029_before.txt'), rd('p1029_after.txt'), rd('p1029_x1.txt')
H_UEV = 4.135667696e-3   # ueV per MHz
L = []
def P(s): L.append(s); print(s)
P('Audyt 1029 -- czesc anomalna Sommerfelda z (m_r/m)^2 (wodor)')
P('zmiana poziomow (po - przed), MHz:')
for k in A:
    if k.startswith('F_') or k.startswith('U_'):
        P('  %-8s %+.6f MHz = %+.3e ueV' % (k, A[k] - B[k], (A[k] - B[k]) * H_UEV))
# prediction written in prereg1029 (sonda p1027 na c3ae4dd4 z i bez CREM_SOMMERFELD_DIRAC_G=1, (x - 1) * czesc anomalna)
PRED = {'F_2P1/2': 0.009211, 'F_2P3/2': -0.004605, 'F_3P1/2': 0.002729, 'F_3P3/2': -0.001365, 'F_3D3/2': 0.000819,
        'F_3D5/2': -0.000546, 'F_4P1/2': 0.001151, 'F_4P3/2': -0.000576, 'F_4D3/2': 0.000345, 'F_4D5/2': -0.000230,
        'F_4F5/2': 0.000164, 'F_4F7/2': -0.000123}
dmax = max(abs(A[k] - B[k] - v) for k, v in PRED.items())
sS = max(abs(A[k] - B[k]) for k in A if k.startswith('F_') and k[3] == 'S')
ha = dmax <= 2e-6 and sS == 0.0
P('H1029a: max |przesuniecie - przewidywanie| %.1e MHz (prog 2e-6), max |dS| %.1e (prog 0) -> %s' % (dmax, sS, 'TAK' if ha else 'NIE'))
P('przelacznik CREM_H_ANOM_X1=1 = przed (sonda): %s' % ('TAK' if V == B else 'NIE'))
P('')
C = 299792458.0
def three(mhz): return '%.4f MHz = %.4f mm = %.6f ueV' % (mhz, C / mhz * 1e-3, mhz * H_UEV)
rows = [('Lamb 2S1/2 - 2P1/2', lambda F: F['F_2S'] - F['F_2P1/2'], 1057.8298, 0.0032, 'Bezginov et al., Science 365, 1007 (2019)', 2),
        ('2P3/2 - 2S1/2', lambda F: F['F_2P3/2'] - F['F_2S'], 9911.200, 0.012, 'Hagley, Pipkin, PRL 72, 1172 (1994)', 2),
        ('2P3/2 - 2P1/2', lambda F: F['F_2P3/2'] - F['F_2P1/2'], 10969.045, 0.015, 'Hagley, Pipkin 1994; Lundeen, Pipkin, PRL 46, 232 (1981)', 1)]
hg = True
for name, f, m, s, cit, lim in rows:
    eb, ea = f(B), f(A)
    zb, za = (eb - m) / s, (ea - m) / s
    hg &= abs(za) < lim
    P('%s: silnik %s' % (name, three(ea)))
    P('   przed %.4f -> po %.4f MHz; wobec %.4f(%g) [%s]: %+.4f -> %+.4f MHz (%+.5f ueV), z %+.2f -> %+.2f (prog |z| < %d)' % (
        eb, ea, m, s, cit, eb - m, ea - m, (ea - m) * H_UEV, zb, za, lim))
P('H1029g: %s' % ('TAK' if hg else 'NIE'))
P('F = 0 / F = 1: zmiana jest w energii poziomu F, nie w kontakcie U -- obie skladowe przesuniete tak samo.')
open(os.path.join(D, 'out', 'ana1029.txt'), 'w').write('\n'.join(L) + '\n')
