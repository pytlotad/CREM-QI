#!/usr/bin/env python3
# Audit 1028: hydrogen n = 2 of the engine vs Yerokhin, Pachucki, Patkos (YPP, arXiv:1809.00462, read on ar5iv 2026-12-12).
# Inputs: out/p1028.txt (engine), out/p1028_nolamb.txt (CREM_NO_H_LAMB=1), out/p1028_g2_nolamb.txt (+ CREM_SOMMERFELD_DIRAC_G=1).
import os
from mpmath import mp, mpf, sqrt
mp.dps = 30
D = os.path.dirname(os.path.abspath(__file__))
def rd(f):
    o = {}
    for line in open(os.path.join(D, 'out', f)):
        k, v = line.split(); o[k] = mpf(v)
    return o
E, N0, G2 = rd('p1028.txt'), rd('p1028_nolamb.txt'), rd('p1028_g2_nolamb.txt')
out = []
def P(s): out.append(s); print(s)
def f(v, d=6): return mp.nstr(v, 15, min_fixed=-30, max_fixed=30) if d is None else ('%+.' + str(d) + 'f') % float(v)
H_UEV = 4.135667696e-3
a, mc2, M, B = E['alpha'], E['me_c2_MHz'], E['mp_over_me'], E['binding_MHz']
r, x = 1 / M, M / (M + 1)
ae = (mpf('2.00231930436092') - 2) / 2          # modules/physical_constants.hpp:38 electronGFactor
# YPP Table VII (MHz), Z = 1, R_C = 0.84087(39) fm
YPP = {'2S': {'SE': '1072.958455', 'Ue': '-26.897303', 'WK': '0.000302', 'Ue(muhad)': '-0.00106', 'SESE': '0.29248', 'SEVP': '0.036015',
              'VPVP': '-0.236911', 'QED(ho)': '0.00023', 'RRM': '-1.633931', 'REC': '0.340469', 'REC(ho)': '-0.003227', 'FNS': '0.13845',
              'NUCL5': '-0.000014', 'NUCL6': '0.000140', 'FNS(rad)': '-0.000017', 'NSE': '0.000585', 'Total': '1044.99466'},
       '2P1/2': {'SE': '-12.858661', 'Ue': '-0.000347', 'WK': '0', 'Ue(muhad)': '0', 'SESE': '0.027253', 'SEVP': '-0.001241', 'VPVP': '-0.000003',
                 'QED(ho)': '-0.000216', 'RRM': '0.011741', 'REC': '-0.016656', 'REC(ho)': '-0.001335', 'FNS': '0', 'NUCL5': '0',
                 'NUCL6': '0.000001', 'FNS(rad)': '0', 'NSE': '0.000001', 'Total': '-12.839463'}}
YPP_LAMB = mpf('1057.83412')     # Table VIII, 1H, GHz -> MHz: 1.057 834 12(23)(13)
BEZ, BEZ_S = mpf('1057.8298'), mpf('0.0032')
for s in YPP:
    tot = sum(mpf(v) for k, v in YPP[s].items() if k != 'Total')
    P('YPP %s: suma wierszy %s MHz, Total %s (roznica %+.2e)' % (s, mp.nstr(tot, 12), YPP[s]['Total'], float(tot - mpf(YPP[s]['Total']))))
P('B silnika %s MHz; x a^2 mc^2/2 %s (roznica %+.1e MHz)' % (mp.nstr(B, 16), mp.nstr(x * a * a * mc2 / 2, 16), float(B - x * a * a * mc2 / 2)))
n = 2
def EDM(kap):
    nr = n - abs(kap); g = sqrt(kap * kap - a * a); Nn = sqrt((nr + g)**2 + a * a)
    return (sqrt(1 - a * a / Nn**2) - 1 + r * a * a / (2 * Nn**2) - r * r * a * a / (2 * n * n) * x) * mc2
ref = {'2S': EDM(-1) + B / 4, '2P1/2': EDM(1) + B / 4}     # E_D + E_M (YPP eqs. 3, 5) above the engine's Bohr level, MHz
P('')
P('Q1: E_L silnika = F - (E_D + E_M + B/4) [YPP rown. (2), (3), (5), stale silnika]')
EL = {}
for s, key in (('2S', 'F_2S'), ('2P1/2', 'F_2P1/2')):
    EL[s] = E[key] - ref[s]
    d = EL[s] - mpf(YPP[s]['Total'])
    P('  %-6s F %s; E_D+E_M+B/4 %s; E_L silnika %s; YPP %s; roznica %+.3f kHz = %+.3e ueV' % (
        s, mp.nstr(E[key], 14), mp.nstr(ref[s], 14), mp.nstr(EL[s], 10), YPP[s]['Total'], float(d) * 1e3, float(d) * H_UEV))
P('  rozklad silnika: czesc bez importu Lamba (CREM_NO_H_LAMB=1) i import:')
for s, key in (('2S', 'F_2S'), ('2P1/2', 'F_2P1/2')):
    P('    %-6s bez Lamba - (E_D+E_M+B/4) %+.6f MHz; import Lamba %+.6f MHz' % (s, float(N0[key] - ref[s]), float(E[key] - N0[key])))
P('    g = 2 (lambda = 1), bez Lamba: F_2S %s, F_2P1/2 %s -> degeneracja Diraca w silniku (roznica %+.1e MHz)' % (
    mp.nstr(G2['F_2S'], 14), mp.nstr(G2['F_2P1/2'], 14), float(G2['F_2P1/2'] - G2['F_2S'])))
lamb_e = E['F_2S'] - E['F_2P1/2']
P('Lamb silnika %s MHz; YPP %s; silnik - YPP %+.3f kHz; YPP - Bezginov %+.3f kHz' % (
    mp.nstr(lamb_e, 10), YPP_LAMB, float(lamb_e - YPP_LAMB) * 1e3, float(YPP_LAMB - BEZ) * 1e3))
P('')
dS, dP = (EL['2S'] - mpf(YPP['2S']['Total'])) * 1e3, (EL['2P1/2'] - mpf(YPP['2P1/2']['Total'])) * 1e3
hs = abs(dP) <= 2
ht = 8 <= (lamb_e - YPP_LAMB) * 1e3 <= 12
P('H1028s (|E_L(2P1/2) silnik - YPP| <= 2 kHz): %s (%+.3f kHz; 2S %+.3f kHz)' % ('TAK' if hs else 'NIE', float(dP), float(dS)))
P('H1028t (Lamb silnik - YPP w [+8; +12] kHz): %s (%+.3f kHz)' % ('TAK' if ht else 'NIE', float(lamb_e - YPP_LAMB) * 1e3))
# H1028r: R_p needed for YPP to meet Bezginov, slope from YPP FNS (dE = 2 FNS dR/R), cross-check Horbatsch-Hessels
R0 = mpf('0.84087'); fns = mpf(YPP['2S']['FNS'])
slope = 2 * fns / R0 * 1e3                                    # kHz / fm
slope_hh = (mpf('-15.3') - mpf('-26.8')) / mpf('0.03423')      # kHz / fm (2S - 2P, HH Tables III, IV)
dR = -(YPP_LAMB - BEZ) * 1e3 / slope
Rn = R0 + dR
hr = abs(Rn - mpf('0.833')) <= mpf('0.010')
P('H1028r: nachylenie Lamba w R_p: YPP FNS %.1f kHz/fm, Horbatsch-Hessels %.1f kHz/fm; R_p dla zgody YPP z Bezginovem %.4f fm '
  'wobec 0,833(10) fm Bezginova (%+.2f sigma) -> %s' % (float(slope), float(slope_hh), float(Rn), float((Rn - mpf('0.833')) / mpf('0.010')),
  'TAK' if hr else 'NIE'))
P('')
P('Q2 (2P1/2): czesc anomalna silnika = F(lambda = |g| - 1) - F(lambda = 1), obie bez importu Lamba:')
anom = N0['F_2P1/2'] - G2['F_2P1/2']
P('  silnik %s MHz' % mp.nstr(anom, 12))
for lab, fac in (('(m_r/m)^1', x), ('(m_r/m)^2', x * x), ('(m_r/m)^3', x**3)):
    t = -ae * a**4 * mc2 * fac / 24
    P('  wiodacy -a_e a^4 mc^2 %s/24 = %s MHz; silnik - ten %+.3f kHz' % (lab, mp.nstr(t, 12), float(anom - t) * 1e3))
# which factor does YPP's RRM row imply?  RRM = sum over QED of (x^p - 1) x term; magnetic one-loop with x^2, the rest of SE with x^3
se = mpf(YPP['2P1/2']['SE']); mag = -ae * a**4 * mc2 / 24 * (a / (2 * mp.pi)) / ae   # one-loop part of the magnetic term (a_e -> a/2pi)
rest = se - mag
for lab, pm in (('magnetyczny x^2, reszta SE x^3', 2), ('magnetyczny x^1, reszta SE x^3', 1), ('wszystko x^3', 3)):
    rrm = mag * (x**pm - 1) + rest * (x**3 - 1)
    P('  RRM 2P1/2 z SE przy zalozeniu "%s": %+.3f kHz (YPP RRM %+.3f kHz)' % (lab, float(rrm) * 1e3, float(mpf(YPP['2P1/2']['RRM'])) * 1e3))
lead_x1 = -ae * a**4 * mc2 * x / 24; lead_x2 = -ae * a**4 * mc2 * x * x / 24
P('  roznica silnika x^1 -> x^2 w czlonie wiodacym: %+.3f kHz; reszta anomalna silnika ponad wiodacy x^1: %+.3f kHz '
  '(rzad a_e (Z a)^6 z dokladnej energii Sommerfelda; YPP ma ten rzad w G_SE, silnik tez w imporcie 1013 -- podwojne liczenie?)' % (
  float(lead_x1 - lead_x2) * 1e3, float(anom - lead_x1) * 1e3))
P('  bilans 2P1/2: zmierzone silnik - YPP %+.3f kHz = x^1 -> x^2 %+.3f + nadwyzka Sommerfelda %+.3f + reszta %+.3f kHz' % (
  float(dP), float(lead_x1 - lead_x2) * 1e3, float(anom - lead_x1) * 1e3, float(dP - (lead_x1 - lead_x2) * 1e3 - (anom - lead_x1) * 1e3)))
open(os.path.join(D, 'out', 'ana1028.txt'), 'w').write('\n'.join(out) + '\n')
