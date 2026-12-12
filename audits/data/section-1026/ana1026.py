#!/usr/bin/env python3
# Audit 1026: chi^2 of the engine against measurements after 1013-1014.
# No runs: every engine number is copied from an output file of an earlier
# audit and checked to occur there verbatim (SRC).  Rule: prereg1026.txt.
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
A14 = 'section-1014/out/ana1014.txt'
A13 = 'section-1013/out/ana1013.txt'
A955 = 'section-955/out/ana955.txt'
MOD = '../../Model.md'

# engine values (MHz unless unit given), each with its source check
E = {}
E['nu0'] = (18498.4108, src(A14, 'after nu0          18498.4108'))
E['nu1'] = (13012.5719, src(A14, 'after nu1          13012.5719'))
E['nu2'] = (8626.8737, src(A14, 'after nu2          8626.8737'))
E['23S1-21P1'] = (11185.5368, src(A14, 'after 2^3S1-2^1P1  11185.5368'))
E['1S-2S_oPs'] = (1233607220.9639, src(A14, 'after 1S-2S_oPs    1233607220.9639'))
E['HFS1S_Ps'] = (203392.9295, src(A14, 'after HFS1S        203392.9295'))
E['tau_pPs'] = (125.161, src(MOD, '125,161 ps / 142,046 ns'))          # ps
E['tau_oPs'] = (142.045709, src(V14, 'tau 142.045709 ns'))              # ns
E['Lamb'] = (1057.8512, src(A13, 'predicted 1057.8512 MHz'))
E['2P32-2S12'] = (9911.2186, src(A13, 'predicted 9911.2186 MHz'))
E['2P32-2P12'] = (10969.0698219, src(V14, 'engine 10969.0698219'))
E['1S-2S_H'] = (2466061413.1832, src(A13, 'predicted 2466061413.1832 MHz'))
E['3D52-3S12'] = (4013.2212, src(A13, '-> 4013.2212 MHz'))
E['HFS2P12_H'] = (59.1687139003, src(V14, 'engine 59.1687139003'))
E['HFS1S_H'] = (1420.4855, src(A955, 'cel modelu 1420.4855 MHz'))
E['HFS2S_H'] = (1420.4855 / 8.0, 'z kodu: HFS1S/8 (quiggaRosnerContactDensity n^-3, brak QED HFS wodoru)')
E['tau_2p_H'] = (1.59572, src(MOD, '1,59572 / 5,27013 ns'))             # ns
E['tau_3p_H'] = (5.27013, src(MOD, '1,59572 / 5,27013 ns'))             # ns
# 1013: the engine equals the import to 7e-7 MHz (H1013a); 'predicted' = engine after 1013
src(A13, 'H1013a (engine change = new terms within 0.01 MHz; U and binding unchanged): True')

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
 ('1S-2S_H', 'H (F-srodek)', 2466061413.187035, 0.000010, 'Parthey et al., PRL 107, 203001 (2011)', 'MHz'),
 ('HFS1S_H', 'H F1-F0', 1420.405751768, 0.000000001, 'Hellwig et al. 1970', 'MHz'),
 ('HFS2S_H', 'H F1-F0', 177.5568343, 0.0000067, 'Kolachevsky et al. 2009', 'MHz'),
]
classP = lambda u, s: u == 'MHz' and s < 1e-3

out = []
P = out.append
P('Audyt 1026 -- zestawienie chi^2 silnika po 1013-1014 (bez biegow)')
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
chiH = sum(r[6]**2 for r in main if r[1].startswith('H'))
nPs = sum(1 for r in main if r[1].startswith('Ps')); nH = len(main) - nPs
P('chi^2 glowne: %.2f / %d  (Ps %.2f / %d, wodor %.2f / %d)' % (chi, len(main), chiPs, nPs, chiH, nH))
for lab, pref in (('p-Ps', 'Ps p'), ('o-Ps', 'Ps o'), ('o-p (oba kanaly)', 'Ps o-p'), ('o/p mieszane', 'Ps o/p')):
    sel = [r for r in main if r[1] == pref]
    if sel: P('  %-18s chi^2 %.2f / %d' % (lab, sum(r[6]**2 for r in sel), len(sel)))
for lab, pref in (('H srodek F', 'H (F-srodek)'), ('H F1-F0', 'H F1-F0'), ('H tempa', 'H')):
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
hc = top[1].startswith('H')
hd = all(abs(r[7]) < 1e-4 for r in cP)
P('H1026a chi^2/N < 2: %s (%.2f)' % ('TAK' if ha else 'NIE', chi / len(main)))
P('H1026b brak |z| > 5 w glownych: %s (max %.2f)' % ('TAK' if hb else 'NIE', max(abs(r[6]) for r in main)))
P('H1026c najwiekszy |z| (R5) to wodor: %s (%s, %s, z %+.2f)' % ('TAK' if hc else 'NIE', top[0], top[1], top[6]))
P('H1026d klasa P wzgl. < 1e-4: %s (max %.2e)' % ('TAK' if hd else 'NIE', max(abs(r[7]) for r in cP)))
P('NASTEPNY CEL (R5): %s (%s), reszta %+.4f %s = z %+.2f wobec %s' % (top[0], top[1], top[5], top[8], top[6], top[9]))
txt = '\n'.join(out) + '\n'
os.makedirs(os.path.join(D, 'out'), exist_ok=True)
open(os.path.join(D, 'out', 'ana1026.txt'), 'w').write(txt)
print(txt)
# POST HOC (after the verdicts, not in the rule): the 1013 import averages the
# new alpha(Z alpha)^6 terms over j in 2P; ana1013 prints the j split
# (2P1/2 - j average +0.006937 MHz, 2P1/2 - 2P3/2 +0.010405 MHz).
src(A13, '2P1/2 minus j average: +0.006937 MHz')
src(A13, 'j split left out (2P1/2 - 2P3/2 of the new terms): +0.010405 MHz')
d12, d32 = 0.006937, 0.006937 - 0.010405
ph = []
ph.append('POST HOC -- scisle j w 2P (rozszczepienie j nowych czlonow 1013, ana1013):')
for k, sh in (('Lamb', -d12), ('2P32-2S12', d32), ('2P32-2P12', d32 - d12)):
    r = [r for r in main if r[0] == k][0]
    d = r[5] + sh
    ph.append('  %-11s reszta %+.4f -> %+.4f MHz (%+.5f ueV), z %+.2f -> %+.2f' % (k, r[5], d, uev(d), r[6], d / r[4]))
chi2j = chi - sum(r[6]**2 for r in main if r[0] in ('Lamb', '2P32-2S12', '2P32-2P12')) + sum(
    ((r[5] + sh) / r[4])**2 for k, sh in (('Lamb', -d12), ('2P32-2S12', d32), ('2P32-2P12', d32 - d12)) for r in main if r[0] == k)
ph.append('  chi^2 glowne ze scislym j: %.2f / %d' % (chi2j, len(main)))
t2 = '\n'.join(ph) + '\n'
open(os.path.join(D, 'out', 'ana1026.txt'), 'a').write('\n' + t2)
print(t2)
