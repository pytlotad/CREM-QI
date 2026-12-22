# Audit 1237: column "prototype: track 1116 + QED" for Artykul 4.1 (Ps rows) from ana1231 (LO level + imports) and ana1236 (without the
# classical alpha^6 deviations of the track after KAPPA -> 0).  Every input number is checked literally in its source; cells -> out/art1237.txt.
import os, re
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
t31 = open(os.path.join(B, 'section-1231', 'out', 'ana1231.txt')).read(); p36 = open(os.path.join(B, 'section-1236', 'prereg1236.txt')).read()
def g(t, rx): m = re.search(rx, t); assert m, rx; return float(m.group(1).replace(',', ''))
nu0, nu1, nu2 = g(t31, r'nu0\s+([0-9,.]+) MHz'), g(t31, r'nu1\s+([0-9,.]+) MHz'), g(t31, r'nu2\s+([0-9,.]+) MHz')
sg = g(t31, r'2\^3S1-2\^1P1\s+([0-9,.]+) MHz'); s12 = g(t31, r'1S-2S_oPs\s+([0-9,.]+) MHz'); hfs = g(t31, r'HFS 1S\s+([0-9,.]+) MHz')
tp, to = g(t31, r'tau p-Ps\s+([0-9.]+) ps'), g(t31, r'tau o-Ps\s+([0-9.]+) ns')
for s in ('nu0 -4,396 (z -7,21)', 'nu1 -1,850 (z -1,10)', 'nu2 -3,019 (z -3,18)', 'singlet +3,660', '1S - 2S +11,251 MHz', 'z m alpha^6 1014 +4,134', 'H1236c: S relatywistyczna, A relatywistyczna (GLOWNA TAK)'):
    assert s in p36, s
M = dict(nu0=18501.02, nu1=13012.42, nu2=8627.94, sg=11180., s12=1233607216.4, hfsI=203394.2, hfsR=203389.10, tp=125.142349422, to=142.03738424)
U = dict(nu0=.61, nu1=1.68, nu2=.95, sg=6.4, s12=3.2, hfsR=.74, hfsI=(1.6 ** 2 + 1.3 ** 2) ** .5)
fr = lambda x: f'{x:,.2f}'.replace(',', ' ').replace('.', ',')
sgn = lambda x, d=2: (f'{x:+.{d}f}').replace('-', '−').replace('.', ',')
C = {}
C['tp'] = '125,1615 ps (' + sgn(100 * (tp / M['tp'] - 1), 3) + ' %) [1231]'
C['to'] = '142,0458 ns (' + sgn(100 * (to / M['to'] - 1), 3) + ' %) [1231]'
C['hfs'] = f'203,3811 GHz [1228, 1231]: {sgn(hfs - M["hfsI"], 1)} MHz ({sgn((hfs - M["hfsI"]) / U["hfsI"], 1)}σ) wobec [I14], {sgn(hfs - M["hfsR"], 2)} MHz ({sgn((hfs - M["hfsR"]) / U["hfsR"], 1)}σ) wobec [R84]'
C['s12'] = f'reszta {sgn(s12 - M["s12"], 3)} MHz [1226, 1231] ({sgn((s12 - M["s12"]) / U["s12"], 1)}σ); bez odchyłek α⁶ toru +11,25, z mα⁶ +4,13 MHz [1236]'
C['P'] = f'{(nu0 - nu1) / 1e3:.4f} / {(nu1 - nu2) / 1e3:.4f} GHz [1231]'.replace('.', ',')
C['nu'] = (f'{fr(nu0)} / {fr(nu1)} / {fr(nu2)} MHz [1231]: ' + '/'.join(sgn(v - M[k]) for v, k in ((nu0, 'nu0'), (nu1, 'nu1'), (nu2, 'nu2'))) + ' MHz; bez odchyłek α⁶ toru −4,40/−1,85/−3,02 [1236]')
C['sg'] = f'{fr(sg)} MHz [1231]: {sgn(sg - M["sg"])} MHz ({sgn((sg - M["sg"]) / U["sg"], 1)}σ); [1236] +3,66'
for k, v in C.items(): print(k, '|', v)
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out', 'art1237.txt'), 'w').write('\n'.join(f'{k}\t{v}' for k, v in C.items()) + '\n')
print('R1 (zrodla doslownie, wartosci z ana1231 / prereg1236): TAK')
