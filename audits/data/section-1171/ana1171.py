# Audit 1171: why the spinless hydrogen 2P3/2 torus (1169 ZH) has a window scatter of 0.117 MHz while the spin runs (1157 P_F0 / P_F1)
# have ~0.003.  No new runs.  Decomposes the level reading of audit 1112, D = HA (EJs + mu/(2 J^2) + k m1 Phi1/(2 pi) - cm),
# into E = HA EJs, J = HA mu/(2 J^2), S = HA k m1 Phi1/(2 pi), C = -HA cm, per 100k window (sin^4) and per cycle (spectrum).
# Needs out/h (runs1157.tar.xz) and out/z (runs1169.tar.xz) unpacked.  Writes out/ana1171.txt.
import os, math, numpy as np
D = DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
p = os.path.join(D, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
def P(t): OUT.append(t); print(t, flush=True)
W7 = [(3e5 + 1e5 * i, 4e5 + 1e5 * i) for i in range(7)]; LW = (3e5, 1e6)
RUNS = [('P_F0', 'h', 'P_F0', 1836.15267343), ('P_F1', 'h', 'P_F1', 1836.15267343),
        ('ZH', 'z', 'ZH', 1836.15267343), ('ZX', 'z', 'ZX', 50.0), ('ZP', 'z', 'ZP', 1.0)]
def comps(path):
    c = cols(path); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = slice(2, 22); k = mu / 8
    dE, dJ = c['EJa'] - c['EJi'], c['dJc']; cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean())
    q = dict(t=c['t'], E=HA * c['EJs'], J=HA * mu / (2 * J * J), S=HA * k * c['m1'] * c['Phi1'] / (2 * math.pi), C=-HA * cm)
    q['D'] = q['E'] + q['J'] + q['S'] + q['C']; return q, c
def head(path):
    return [l.strip() for l in open(path) if l.startswith('# 871') or l.startswith('# 1159') or l.startswith('# 1107')][:2]
res = {}
for name, sub, fn, M1 in RUNS:
    MT = M1 + 1; mu = M1 / MT
    path = os.path.join(DD, 'out', sub, 'runs', fn + '.txt'); q, c = comps(path)
    P(f'== {name} (M1 {M1}, mu {mu:.12f}); naglowek: ' + ' | '.join(h[:160] for h in head(path)))
    wv = {k: np.array([av(q, k, *w) for w in W7]) for k in 'DEJSC'}
    sd = {k: float(np.std(wv[k], ddof=1)) for k in 'DEJSC'}
    P('  okna D: ' + ' '.join(f'{v - wv["D"].mean():+.4f}' for v in wv['D']) + f'  (wzgledem sredniej); std D {sd["D"]:.4f} MHz')
    P('  std okien skladnikow [MHz]: ' + ', '.join(f'{k} {sd[k]:.4f}' for k in 'EJSC'))
    cc = np.corrcoef(np.vstack([wv[k] for k in 'EJC']))
    P(f'  korelacje okien: E-J {cc[0,1]:+.3f}, E-C {cc[0,2]:+.3f}, J-C {cc[1,2]:+.3f}; std (E + J) {float(np.std(wv["E"] + wv["J"], ddof=1)):.4f}')
    u = (q['t'] >= LW[0]) & (q['t'] <= LW[1]); t = q['t'][u]; dt = float(np.median(np.diff(t))); tg = np.arange(t[0], t[-1], dt)
    spec = {}
    for k in 'DEJC':
        y = np.interp(tg, t, q[k][u]); y = y - np.polyval(np.polyfit(tg, y, 1), tg); F = np.fft.rfft(y); pw = np.abs(F) ** 2; pw[0] = 0
        tot = pw.sum(); idx = np.argsort(pw)[::-1][:3]; fr = np.fft.rfftfreq(len(y), dt)
        spec[k] = [(1 / fr[i] if fr[i] > 0 else float('inf'), float(pw[i] / tot), float(2 * np.abs(F[i]) / len(y))) for i in idx]
        P(f'  widmo {k} (okno 3e5-1e6, cykl {dt:.3f}; std {float(np.std(y)):.4f}): ' + '; '.join(f'T {T:.4g} udzial {f:.3f} amp {a:.4f}' for T, f, a in spec[k]))
    res[name] = dict(sd=sd, wv=wv, spec=spec, dt=dt)
ref1169 = 0.1172; ref1167 = {'P_F0': [-1.4908, -1.4901, -1.4972, -1.4907, -1.4875, -1.4908, -1.4898], 'P_F1': [-1.4898, -1.4885, -1.4927, -1.4882, -1.4853, -1.4785, -1.4860]}
kz = abs(res['ZH']['sd']['D'] - ref1169) <= 1e-4
kh = all(abs(float(np.std(res[n]['wv']['D'], ddof=1)) - float(np.std(ref1167[n], ddof=1))) <= 1e-4 for n in ref1167)
P(f'H1171k: {"TAK" if kz and kh else "NIE"} (ZH std {res["ZH"]["sd"]["D"]:.4f} wobec {ref1169}; P_F0/P_F1 std ' + ', '.join(f'{res[n]["sd"]["D"]:.4f} wobec {float(np.std(ref1167[n], ddof=1)):.4f}' for n in ref1167) + ')')
sz = res['ZH']['sd']; top = max('EJC', key=lambda k: sz[k]); cls = {'E': 'dynamika poziomu (E)', 'J': 'odczyt J', 'C': 'poprawka srodka masy (C)'}[top]
comp = all(max(res[n]['sd']['E'], res[n]['sd']['J']) >= 5 * res[n]['sd']['D'] for n in ('P_F0', 'P_F1'))
compz = max(sz['E'], sz['J']) >= 5 * sz['D']
P(f'H1171d: najwiekszy skladnik ZH: {top} -> {cls}; kompensacja E/J w biegach ze spinem (F0 i F1): {"TAK" if comp else "NIE"}; w ZH: {"TAK" if compz else "NIE"}')
T, f, a = res['ZH']['spec']['D'][0]
P(f'H1171p: ZH D -- szczyt T {T:.4g} j.a., udzial {f:.3f} -> {"okresowe" if f >= 0.5 else "nieokresowe"}')
open(os.path.join(DD, 'out', 'ana1171.txt'), 'w').write('\n'.join(OUT) + '\n')
