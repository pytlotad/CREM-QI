#!/usr/bin/env python3
# Audit 1027: exact j of the alpha (Z alpha)^6 terms of import 25 (hydrogen).  Reads the probe p1027 before / after / with
# CREM_H_LAMB6_J_AVG=1 and evaluates the prereg hypotheses H1027a, g (b, c, v from the regression and validation files).
import os
D = os.path.dirname(os.path.abspath(__file__))
def rd(f):
    o = {}
    for line in open(os.path.join(D, 'out', f)):
        k, v = line.split(); o[k] = float(v)
    return o
B, A, V = rd('p1027_before.txt'), rd('p1027_after.txt'), rd('p1027_avg.txt')
H_UEV = 4.135667696e-3   # ueV per MHz
L = []
def P(s): L.append(s); print(s)
P('Audyt 1027 -- scisle j czlonow alpha (Z alpha)^6 (wodor)')
P('zmiana poziomow (po - przed), MHz:')
for k in A:
    if k.startswith('F_') or k.startswith('U_'):
        P('  %-8s %+.6f MHz = %+.3e ueV' % (k, A[k] - B[k], (A[k] - B[k]) * H_UEV))
sS = max(abs(A[k] - B[k]) for k in A if k.startswith('F_') and k[3] == 'S')
ha = abs(A['F_2P1/2'] - B['F_2P1/2'] - 0.006937) <= 1e-5 and abs(A['F_2P3/2'] - B['F_2P3/2'] + 0.003468) <= 1e-5 and sS <= 1e-9
P('H1027a: 2P1/2 %+.6f (cel +0,006937), 2P3/2 %+.6f (cel -0,003468), max |dS| %.1e -> %s' % (
    A['F_2P1/2'] - B['F_2P1/2'], A['F_2P3/2'] - B['F_2P3/2'], sS, 'TAK' if ha else 'NIE'))
P('przelacznik CREM_H_LAMB6_J_AVG=1 = przed (sonda): %s' % ('TAK' if V == B else 'NIE'))
P('')
C = 299792458.0
def three(mhz): return '%.4f MHz = %.4f mm = %.6f ueV' % (mhz, C / mhz * 1e-3, mhz * H_UEV)
rows = [('Lamb 2S1/2 - 2P1/2', lambda F: F['F_2S'] - F['F_2P1/2'], 1057.8298, 0.0032, 'Bezginov et al., Science 365, 1007 (2019)', 5),
        ('2P3/2 - 2S1/2', lambda F: F['F_2P3/2'] - F['F_2S'], 9911.200, 0.012, 'Hagley, Pipkin, PRL 72, 1172 (1994)', 2),
        ('2P3/2 - 2P1/2', lambda F: F['F_2P3/2'] - F['F_2P1/2'], 10969.045, 0.015, 'Hagley, Pipkin 1994; Lundeen, Pipkin, PRL 46, 232 (1981)', 2)]
hg = True
for name, f, m, s, cit, lim in rows:
    eb, ea = f(B), f(A)
    zb, za = (eb - m) / s, (ea - m) / s
    hg &= abs(za) < lim
    P('%s: silnik %s' % (name, three(ea)))
    P('   przed %.4f -> po %.4f MHz; wobec %.4f(%g) [%s]: %+.4f -> %+.4f MHz (%+.5f ueV), z %+.2f -> %+.2f (prog |z| < %d)' % (
        eb, ea, m, s, cit, eb - m, ea - m, (ea - m) * H_UEV, zb, za, lim))
P('H1027g: %s' % ('TAK' if hg else 'NIE'))
P('F = 0 / F = 1: rozszczepienie j nowych czlonow nie zalezy od F -- obie skladowe przesuniete tak samo (energia poziomu, nie kontakt).')
open(os.path.join(D, 'out', 'ana1027.txt'), 'w').write('\n'.join(L) + '\n')
