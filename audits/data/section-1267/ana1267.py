# Audit 1267: relativistic scale of the track-1116 2P spin constants: 1214 spin runs at C 274 vs C 137 (out/ana1214.txt); s137 = (R137/R274 - 1)/0.75.
import os, re, math, numpy as np
D = DD = os.path.dirname(os.path.abspath(__file__)); RUNS = os.path.join(D, 'out', 'runs'); OUT = []
p = os.path.join(D, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')]); D = DD; RUNS = os.path.join(DD, 'out', 'runs')   # exec overwrites D, RUNS
def P(t): OUT.append(t); print(t, flush=True)
mu = 0.5; WL = (1e5, 2e5); EV = 4.135667696e-3
def lev(fn):   # as ana1214
    c = cols(fn); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = slice(2, 22); k = mu / 8; dE, dJ = c['EJa'] - c['EJi'], c['dJc']
    cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean()); R = dict(t=c['t'], E=HA * (c['EJs'] - cm), x=c['L'] - c['Lcm'] - 1.5)
    u = (c['t'] >= WL[0]) & (c['t'] <= WL[1]); return dict(E=av(R, 'E', *WL), J=float(J[u].mean()), x=av(R, 'x', *WL), ok=c['ok'])
ref = {k: lev(os.path.join(RUNS, f'P_ZP_{k}_274.txt')) for k in ('k2', 'k4')}; ok = all(r['ok'] and abs(r['J'] - 2) <= 1e-4 and abs(r['x']) <= 1e-3 for r in ref.values())
sp = {}
for n in ('UP_k2', 'DN_k2', 'UP_k4', 'AP_k2'):
    r = lev(os.path.join(RUNS, n + '_274.txt')); sp[n] = r['E'] - ref[n[-2:]]['E']; h = r['ok'] and abs(r['J'] - 2) <= 1e-4 and abs(r['x']) <= 1e-3; ok &= h
    P(f"  {n}_274: END bez STOP {r['ok']}, J - 2 {r['J'] - 2:+.3e}, x {r['x']:+.3e}; spin {sp[n]:+.4f} MHz = {sp[n] * EV:+.5f} ueV; x (274/137)^2 {sp[n] * 4:+.4f} MHz")
P(f"V: {'TAK' if ok else 'NIE'}")
t = open(os.path.join(DD, '..', 'section-1214', 'out', 'ana1214.txt')).read()
g = lambda rx: float(re.search(rx, t).group(1))
S137 = {n: g(rf'  {n}: END.*?spin = E - E\(P_ZP_k\d\) ([-+0-9.]+) MHz') for n in ('UP_k2', 'DN_k2', 'UP_k4', 'AP_k2')}
q = {'SO': ((S137['UP_k2'] - S137['DN_k2']) / 2, (sp['UP_k2'] - sp['DN_k2']) / 2), 'T0': ((S137['UP_k2'] + S137['DN_k2']) / 2, (sp['UP_k2'] + sp['DN_k2']) / 2), 'AP': (S137['AP_k2'], sp['AP_k2'])}
aP, tP = 2741.696, 457.393; s137 = {}
for k, (v137, v274) in q.items():
    s137[k] = (v137 / (4 * v274) - 1) / 0.75
    P(f'  {k}: C 137 {v137:+.4f} MHz, C 274 {v274:+.4f} MHz (x 4: {4 * v274:+.4f}); R137/R274 - 1 {v137 / (4 * v274) - 1:+.3e}; s137 {s137[k]:+.3e}')
ea = s137['SO'] * aP; P(f'  a: s137(SO) a_P {ea:+.4f} MHz wobec da +0,143')
v = 'skala relatywistyczna' if abs(ea - .143) <= .07 else ('nie skala' if abs(ea) <= .05 else 'posrednie'); P(f'H1267 (GLOWNA, spin-orbita): {v}')
for k, dt in (('AP', .029), ('T0', .114)):
    e = s137[k] * tP; P(f"H1267t ({k}): s137 t {e:+.4f} MHz wobec {dt:+.3f} -> {'skala' if abs(e - dt) <= .07 else 'nie'}")
P(f"raport blokada: UP k4 / k2 - 1 przy C 274 {sp['UP_k4'] / sp['UP_k2'] - 1:+.2e} (C 137 {S137['UP_k4'] / S137['UP_k2'] - 1:+.2e})")
# variant A of 1266 with a, t rescaled by 1/(1 + s137): nu_J = c - (a X_J + t T_J)
X = {0: -2, 1: -1, 2: 1}; T = {0: -4., 1: 2., 2: -.4}; t66 = open(os.path.join(DD, '..', 'section-1266', 'out', 'ana1266.txt')).read()
blk = t66[t66.index('wariant A'):t66.index('wariant B')]
MEAS = {0: (18501.02, 0.61, 'Gurung 2020'), 1: (13012.42, 1.68, 'Hagena 1993'), 2: (8627.94, 0.95, 'Sheldon 2023')}; ENG = {0: 18498.410849, 1: 13012.571853, 2: 8626.873662}
st = s137['AP'] if abs(s137['AP'] * tP - .029) <= abs(s137['T0'] * tP - .114) else s137['T0']
for j in (0, 1, 2):
    vA = float(re.search(rf'  nu{j}\s+([0-9,.]+) MHz', blk).group(1).replace(',', '')); vn = vA + s137['SO'] * aP * X[j] + st * tP * T[j]; m, sg, rf = MEAS[j]
    P(f'  raport A bez skali: nu{j} {vn:,.3f} MHz = {299792.458 / vn:.4f} mm = {vn * EV:.4f} ueV; {rf}: {vn - m:+.3f} MHz (z {(vn - m) / sg:+.2f}); silnik {vn - ENG[j]:+.3f} MHz (bylo {vA - ENG[j]:+.3f})')
P('kanaly: o-Ps (UP, DN: tryplet M_S = +-1; nu_J), AP raport (M_S = 0); p-Ps -- 2^1P1 regula singletu bez zmian')
open(os.path.join(DD, 'out', 'ana1267.txt'), 'w').write('\n'.join(OUT) + '\n')
