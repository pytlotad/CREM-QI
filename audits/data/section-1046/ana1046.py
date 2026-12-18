#!/usr/bin/env python3
# Audit 1046: chi^2 of the engine against measurements after 1027-1045 (copy of ana1026.py).
# No runs: every engine number is copied from an output file of an earlier
# audit and checked to occur there verbatim (SRC).  Rule: prereg1046.txt.
import math, os, sys
D = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(D, '..')
H_EV = 4.135667696e-15 * 1e6      # eV per MHz  (h in eV s x 1e6)
C_NM = 299792458e9 / 1e6          # nm * MHz
def ev(mhz): return mhz * H_EV
def uev(mhz): return mhz * H_EV * 1e6
def nm(mhz): return C_NM / mhz

def src(path, text):
    with open(os.path.join(R, path)) as f:
        if text not in f.read():
            sys.exit('SOURCE CHECK FAILED: %r not in %s' % (text, path))
    return path

V14 = 'section-1014/out/validation_after.txt'
V43 = 'section-1043/out/validation.txt'
A14 = 'section-1014/out/ana1014.txt'
A13 = 'section-1013/out/ana1013.txt'
A955 = 'section-955/out/ana955.txt'
P30 = 'section-1030/out/p1030_after.txt'
P44 = 'section-1044/out/p1044_langer_16000_new.txt'
P45 = 'section-1045/out/p1045_D.txt'
MOD = '../../Model.md'
def lvl(name, val):            # level energy line of p1030_after, checked verbatim
    src(P30, '%s %s\n' % (name, val)); return float(val)
F2S, F2P1, F2P3 = lvl('F_2S', '-12636.029389'), lvl('F_2P1/2', '-13693.863760'), lvl('F_2P3/2', '-2724.819004')
F3S, F3D5 = lvl('F_3S', '-4552.716040'), lvl('F_3D5/2', '-539.495375')
for a in ('section-1027/out/ana1027.txt', 'section-1029/out/ana1029.txt', 'section-1030/out/ana1030.txt'):
    for n in ('F_1S', 'F_2S', 'F_3S'): src(a, '%-8s +0.000000 MHz' % n)   # S levels unchanged since 1013

# engine values (MHz unless unit given), each with its source check
E = {}
E['nu0'] = (18498.4108, src(A14, 'after nu0          18498.4108'))
E['nu1'] = (13012.5719, src(A14, 'after nu1          13012.5719'))
E['nu2'] = (8626.8737, src(A14, 'after nu2          8626.8737'))
E['23S1-21P1'] = (11185.5368, src(A14, 'after 2^3S1-2^1P1  11185.5368'))
E['1S-2S_oPs'] = (1233607220.9639, src(A14, 'after 1S-2S_oPs    1233607220.9639'))
E['HFS1S_Ps'] = (203392.9295, src(A14, 'after HFS1S        203392.9295'))
src(V43, 'HFS 1s Ps [GHz]: engine 203.392929452'); src(V43, '1S-2S residual [MHz]: engine 4.56390118599')   # Ps unchanged
E['tau_pPs'] = (125.161, src(MOD, '125,161 ps / 142,046 ns'))          # ps
E['tau_oPs'] = (142.045709, src(V43, 'tau 142.045709 ns'))              # ns
E['Lamb'] = (F2S - F2P1, P30 + ' F_2S - F_2P1/2')
E['2P32-2S12'] = (F2P3 - F2S, P30 + ' F_2P3/2 - F_2S')
E['2P32-2P12'] = (10969.0447564, src(V43, 'engine 10969.0447564'))
E['1S-2S_H'] = (2466061413.1832, src(A13, 'predicted 2466061413.1832 MHz') + ' (S bez zmian 1027-1030)')
E['3D52-3S12'] = (F3D5 - F3S, P30 + ' F_3D5/2 - F_3S')
E['HFS2P12_H'] = (59.1687139003, src(V43, 'engine 59.1687139003'))
E['HFS1S_H'] = (1420.399280851, 'sonda p1148 (audyt 1148: kontakt x czynnik teorii Eides 2001 Tab. XIX)')   # do 1147: 1420.4855 (cel modelu 955)
E['HFS2S_H'] = (177.556029231, 'sonda p1148 (audyt 1148: (E1S + D21 Karshenboim-Ivanov 2002)/8)')   # do 1147: 1420.4855/8
E['tau_2p_H'] = (1.59572, src(MOD, '1,59572 / 5,27013 ns'))             # ns
E['tau_3p_H'] = (5.27013, src(MOD, '1,59572 / 5,27013 ns'))             # ns
E['gJ_H'] = (-17.7075147018, src(V43, 'g_J/g_s - 1 [1e-6]: engine -17.7075147018'))   # ppm
src(P44, 'F 1  srednia po n: g_J/g_s - 1 = -17.7075 e-6  g_p(H)/g_p - 1 = -17.7323 e-6  (1+de)/(1+dp) - 1 = +0.02482 e-6')
src(P44, 'F 0  srednia po n: g_J/g_s - 1 = -17.7075 e-6  g_p(H)/g_p - 1 = -17.7328 e-6  (1+de)/(1+dp) - 1 = +0.02527 e-6')
muH = {'F1': 0.02482, 'F0': 0.02527}
src(P45, 'F 1  srednia po n: g_J/g_s - 1 = -17.7147 e-6  g_p(H)/g_p - 1 = -17.7430 e-6')
src(P45, 'F 0  srednia po n: g_J/g_s - 1 = -17.7147 e-6  g_p(H)/g_p - 1 = -17.7427 e-6')
muD = {'F3/2': ((1 - 17.7430e-6) / (1 - 17.7147e-6) - 1) * 1e6, 'F1/2': ((1 - 17.7427e-6) / (1 - 17.7147e-6) - 1) * 1e6}
E['muH'] = (sum(muH.values()) / 2, P44 + ' (srednia F = 0, F = 1)')
E['muD'] = (sum(muD.values()) / 2, P45 + ' (srednia F = 1/2, F = 3/2)')
# 1013: the engine equals the import to 7e-7 MHz (H1013a); 'predicted' = engine after 1013

def tau_from_rate(lam, s):  # rate in us^-1 -> (tau, sigma) in ps or ns
    return 1.0 / lam, s / lam**2
tp, sp = tau_from_rate(7990.9, 1.7);  tp, sp = tp * 1e6, sp * 1e6        # ps
to, so = tau_from_rate(7.0404, math.hypot(0.0010, 0.0008)); to, so = to * 1e3, so * 1e3  # ns

# (key, channel, value, sigma, citation, unit)
M = [
 ('nu0', 'Ps o', 18501.02, 0.61, 'Gurung et al., PRL 125, 073002 (2020)', 'MHz'),
 ('nu0', 'Ps o', 18499.65, math.hypot(1.20, 4.00), 'Hagena et al., PRL 71, 2887 (1993)', 'MHz'),
 ('nu1', 'Ps o', 13012.42, math.hypot(0.67, 1.54), 'Hagena et al. 1993', 'MHz'),
 ('nu2', 'Ps o', 8627.94, 0.95, 'Sheldon et al., PRL 131, 043001 (2023)', 'MHz'),
 ('nu2', 'Ps o', 8624.38, math.hypot(0.54, 1.40), 'Hagena et al. 1993', 'MHz'),
 ('23S1-21P1', 'Ps o/p', 11180.0, math.hypot(5, 4), 'Ley et al., Hyperfine Interact. 89, 327 (1994)', 'MHz'),
 ('1S-2S_oPs', 'Ps o', 1233607216.4, 3.2, 'Fee et al., PRL 70, 1397 (1993)', 'MHz'),
 ('HFS1S_Ps', 'Ps o-p', 203389.10, 0.74, 'Ritter et al., PRA 30, 1331 (1984)', 'MHz'),
 ('HFS1S_Ps', 'Ps o-p', 203394.2, math.hypot(1.6, 1.3), 'Ishida et al., PLB 734, 338 (2014)', 'MHz'),
 ('tau_pPs', 'Ps p', tp, sp, 'Al-Ramadhan, Gidley, PRL 72, 1632 (1994)', 'ps'),
 ('tau_oPs', 'Ps o', to, so, 'Vallery et al., PRL 90, 203402 (2003)', 'ns'),
 ('Lamb', 'H (F-srodek)', 1057.8298, 0.0032, 'Bezginov et al., Science 365, 1007 (2019)', 'MHz'),
 ('2P32-2S12', 'H (F-srodek)', 9911.200, 0.012, 'Hagley, Pipkin, PRL 72, 1172 (1994)', 'MHz'),
 ('2P32-2P12', 'H (F-srodek)', 10969.045, 0.015, 'Hagley, Pipkin 1994; Lundeen, Pipkin, PRL 46, 232 (1981)', 'MHz'),
 ('3D52-3S12', 'H (F-srodek)', 4013.204, 0.078, 'Clark et al. 1979', 'MHz'),
 ('HFS2P12_H', 'H F1-F0', 59.22, 0.14, 'Lundeen, Jessop, Pipkin, PRL 34, 377 (1975)', 'MHz'),
 ('tau_2p_H', 'H', 1.600, 0.004, 'Bickel, Goodman, Phys. Rev. 148, 1 (1966)', 'ns'),
 ('tau_3p_H', 'H', 5.58, 0.13, 'Bickel, Goodman 1966', 'ns'),
 ('gJ_H', 'H g (F0=F1)', -17.709, 0.013, 'Tiedeman, Robinson, PRL 39, 602 (1977)', 'ppm'),
 ('muH', 'H g (sr. F)', 0.0272082, 0.0100, 'Winkler et al., PRA 5, 83 (1972) (CODATA D41) / wolne: Fan 2023, Schneider 2017', 'ppm'),
 ('muD', 'D g (sr. F)', -0.0342038, 0.0114, 'MIT-84 (CODATA 2022 D42) / wolne: Neronov-Seregin 2012 + sigma_dp', 'ppm'),
 ('1S-2S_H', 'H (F-srodek)', 2466061413.187035, 0.000010, 'Parthey et al., PRL 107, 203001 (2011)', 'MHz'),
 ('HFS1S_H', 'H F1-F0', 1420.405751768, 0.000000001, 'Hellwig et al. 1970', 'MHz'),
 ('HFS2S_H', 'H F1-F0', 177.5568343, 0.0000067, 'Kolachevsky et al. 2009', 'MHz'),
]
classP = lambda u, s: u == 'MHz' and s < 1e-3

out = []
P = out.append
P('Audyt 1046 -- zestawienie chi^2 silnika po 1027-1045 (bez biegow)')
P('zrodla liczb silnika:')
for k, (v, s) in E.items(): P('  %-11s %-20.10g %s' % (k, v, s))
P('')
P('%-11s %-12s %-20s %-14s %-14s %-9s %-12s %s' % ('linia', 'kanal', 'silnik', 'pomiar', 'reszta', 'z', 'wzgl.', 'pomiar (cytat)'))
rows = []
for k, ch, v, s, cit, u in M:
    e = E[k][0]; d = e - v; z = d / s; rel = d / v
    P_ = classP(u, s)
    rows.append((k, ch, e, v, s, d, z, rel, u, cit, P_))
    extra = ' = %+.5f ueV' % uev(d) if u == 'MHz' else ''
    P('%-11s %-12s %-20.10f %-.10g(%.2g) %+.6g %s%s  z %+8.2f  %+.2e  %s%s' % (
        k, ch, e, v, s, d, u, extra, z, rel, cit, '  [klasa P]' if P_ else ''))
P('')
P('linie w trzech jednostkach (silnik):')
for k in ('nu0', 'nu1', 'nu2', '23S1-21P1', 'HFS1S_Ps', 'Lamb', '2P32-2S12', '2P32-2P12', '3D52-3S12', 'HFS2P12_H', 'HFS1S_H', 'HFS2S_H'):
    f = E[k][0]
    P('  %-11s %.6f MHz = %.6g nm = %.6e eV' % (k, f, nm(f), ev(f)))
for k in ('1S-2S_oPs', '1S-2S_H'):
    f = E[k][0]
    P('  %-11s %.4f MHz = %.7f nm = %.9f eV' % (k, f, nm(f), ev(f)))
P('')
main = [r for r in rows if not r[10]]
cP = [r for r in rows if r[10]]
chi = sum(r[6]**2 for r in main)
chiPs = sum(r[6]**2 for r in main if r[1].startswith('Ps'))
chiH = sum(r[6]**2 for r in main if r[1][0] in 'HD')
nPs = sum(1 for r in main if r[1].startswith('Ps')); nH = len(main) - nPs
P('chi^2 glowne: %.2f / %d  (Ps %.2f / %d, wodor+deuter %.2f / %d)' % (chi, len(main), chiPs, nPs, chiH, nH))
for lab, pref in (('p-Ps', 'Ps p'), ('o-Ps', 'Ps o'), ('o-p (oba kanaly)', 'Ps o-p'), ('o/p mieszane', 'Ps o/p')):
    sel = [r for r in main if r[1] == pref]
    if sel: P('  %-18s chi^2 %.2f / %d' % (lab, sum(r[6]**2 for r in sel), len(sel)))
for lab, pref in (('H srodek F', 'H (F-srodek)'), ('H F1-F0', 'H F1-F0'), ('H tempa', 'H'), ('H g_J', 'H g (F0=F1)'), ('H mu_e/mu_p', 'H g (sr. F)'), ('D mu_d/mu_e', 'D g (sr. F)')):
    sel = [r for r in main if r[1] == pref]
    if sel: P('  %-18s chi^2 %.2f / %d' % (lab, sum(r[6]**2 for r in sel), len(sel)))
P('chi^2 bez Lamba (jedna linia): %.2f / %d' % (chi - [r for r in main if r[0] == 'Lamb'][0][6]**2, len(main) - 1))
P('')
P('ranking |z| (glowne):')
for r in sorted(main, key=lambda r: -abs(r[6])):
    P('  %+8.2f  %-11s %-12s %s' % (r[6], r[0], r[1], r[9]))
P('klasa P:')
for r in cP:
    P('  %-11s reszta %+.6g MHz = %+.4f ueV, wzgl. %+.2e, z %+.3g' % (r[0], r[5], uev(r[5]), r[7], r[6]))
# mutual consistency of double measurements
P('')
P('zgodnosc wzajemna podwojnych pomiarow:')
from collections import defaultdict
g = defaultdict(list)
for r in main: g[r[0]].append(r)
for k, rs in g.items():
    if len(rs) == 2:
        a, b = rs; t = (a[3] - b[3]) / math.hypot(a[4], b[4])
        P('  %-11s %s vs %s: %+.2f sigma' % (k, a[9].split(',')[0], b[9].split(',')[0], t))
# R5 target
top = None
for r in sorted(main, key=lambda r: -abs(r[6])):
    rs = g[r[0]]
    if len(rs) == 2:
        a, b = rs; t = abs(a[3] - b[3]) / math.hypot(a[4], b[4])
        if t > 2 and not (abs(a[6]) > 3 and abs(b[6]) > 3):
            P('  R5: %s (%s) pominiety -- pomiary niezgodne %.2f sigma, |z| > 3 nie wobec obu' % (r[0], r[9], t)); continue
    top = r; break
P('')
ha = chi / len(main) < 2
hb = all(abs(r[6]) <= 5 for r in main)
hc = top[1].startswith('Ps')
hd = all(abs(r[7]) < 1e-4 for r in cP)
H7 = ('Lamb', '2P32-2S12', '2P32-2P12', '3D52-3S12', 'HFS2P12_H', 'tau_2p_H', 'tau_3p_H')
chiH7 = sum(r[6]**2 for r in main if r[0] in H7)
zch = []
for lab, d, (k, s_) in (('mu(H)', muH, ('muH', 0.0100)), ('mu(D)', muD, ('muD', 0.0114))):
    meas = [r for r in main if r[0] == k][0][3]
    for ch, v in d.items(): zch.append((lab, ch, v, (v - meas) / s_))
zg = [r for r in main if r[0] == 'gJ_H'][0][6]
he = chiH7 < 15
hn = abs(zg) < 2 and all(abs(z) < 2 for *_, z in zch)
P('kanaly F nowych wierszy: g_J (F = 0 = F = 1, 1042) z %+.2f; ' % zg + '; '.join('%s %s %+.5f ppm z %+.2f' % (a, b, v, z) for a, b, v, z in zch))
P('chi^2 wodoru (7 wierszy 1026): %.2f / 7 (1026: 56,87)' % chiH7)
P('H1046a chi^2/N < 2: %s (%.2f / %d = %.2f)' % ('TAK' if ha else 'NIE', chi, len(main), chi / len(main)))
P('H1046b brak |z| > 5 w glownych: %s (max %.2f)' % ('TAK' if hb else 'NIE', max(abs(r[6]) for r in main)))
P('H1046c najwiekszy |z| (R5) to Ps: %s (%s, %s, z %+.2f)' % ('TAK' if hc else 'NIE', top[0], top[1], top[6]))
P('H1046d klasa P wzgl. < 1e-4: %s (max %.2e)' % ('TAK' if hd else 'NIE', max(abs(r[7]) for r in cP)))
P('H1046e chi^2 wodoru (7 wierszy) < 15: %s (%.2f)' % ('TAK' if he else 'NIE', chiH7))
P('H1046n nowe wiersze |z| < 2 w kazdym kanale: %s' % ('TAK' if hn else 'NIE'))
P('NASTEPNY CEL (R5): %s (%s), reszta %+.4f %s = z %+.2f wobec %s' % (top[0], top[1], top[5], top[8], top[6], top[9]))
txt = '\n'.join(out) + '\n'
os.makedirs(os.path.join(D, 'out'), exist_ok=True)
open(os.path.join(D, 'out', 'ana1046.txt'), 'w').write(txt)
print(txt)
