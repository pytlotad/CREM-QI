#!/usr/bin/env python3
# Audit 1030: anomalous part of the Sommerfeld spin-orbit at leading order only (a_e (Z a)^6 left to G_SE, hydrogen).  Reads the
# probe p1030 before / after / with CREM_H_ANOM_EXACT=1 and p1028 on the new tree (out/ana1028_new.txt, ana1028 unchanged);
# evaluates H1030a, t, g (b, c, v from the regression and validation files).
import os
D = os.path.dirname(os.path.abspath(__file__))
def rd(f):
    o = {}
    for line in open(os.path.join(D, 'out', f)):
        k, v = line.split(); o[k] = float(v)
    return o
B, A, V = rd('p1030_before.txt'), rd('p1030_after.txt'), rd('p1030_exact.txt')
H_UEV = 4.135667696e-3   # ueV per MHz
L = []
def P(s): L.append(s); print(s)
P('Audyt 1030 -- czesc anomalna Sommerfelda tylko w rzedzie wiodacym (wodor)')
P('zmiana poziomow (po - przed), MHz:')
for k in A:
    if k.startswith('F_') or k.startswith('U_'):
        P('  %-8s %+.6f MHz = %+.3e ueV' % (k, A[k] - B[k], (A[k] - B[k]) * H_UEV))
# prediction written in prereg1030 (sonda p1029 na 258ccea3 z i bez CREM_SOMMERFELD_DIRAC_G=1, czlon wiodacy - czesc anomalna)
PRED = {'F_2P1/2': 0.000700, 'F_2P3/2': -0.000145, 'F_3P1/2': 0.000207, 'F_3P3/2': -0.000051, 'F_3D3/2': 0.000016,
        'F_3D5/2': -0.000007, 'F_4P1/2': 0.000084, 'F_4P3/2': -0.000022, 'F_4D3/2': 0.000008, 'F_4D5/2': -0.000003,
        'F_4F5/2': 0.000002, 'F_4F7/2': -0.000000}
dmax = max(abs(A[k] - B[k] - v) for k, v in PRED.items())
sS = max(abs(A[k] - B[k]) for k in A if k.startswith('F_') and k[3] == 'S')
ha = dmax <= 2e-6 and sS == 0.0
P('H1030a: max |przesuniecie - przewidywanie| %.1e MHz (prog 2e-6), max |dS| %.1e (prog 0) -> %s' % (dmax, sS, 'TAK' if ha else 'NIE'))
P('przelacznik CREM_H_ANOM_EXACT=1 = przed (sonda): %s' % ('TAK' if V == B else 'NIE'))
import re
t = open(os.path.join(D, 'out', 'ana1028_new.txt')).read()
dP = float(re.search(r'2P1/2  F .*roznica ([-+0-9.]+) kHz', t).group(1)); dS = float(re.search(r'2S     F .*roznica ([-+0-9.]+) kHz', t).group(1))
dL = float(re.search(r'silnik - YPP ([-+0-9.]+) kHz', t).group(1))
P('H1030t (ana1028 na nowym drzewie): E_L(2P1/2) - YPP %+.3f kHz, 2S %+.3f kHz, Lamb - YPP %+.3f kHz (progi |.| <= 0,5) -> %s' % (
    dP, dS, dL, 'TAK' if abs(dP) <= 0.5 and abs(dL) <= 0.5 else 'NIE'))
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
P('H1030g: %s' % ('TAK' if hg else 'NIE'))
P('F = 0 / F = 1: zmiana jest w energii poziomu F, nie w kontakcie U -- obie skladowe przesuniete tak samo.')
open(os.path.join(D, 'out', 'ana1030.txt'), 'w').write('\n'.join(L) + '\n')
