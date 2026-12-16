# Audit 1097: rules H1097h, l, d, r, s (prereg1097.txt).  Reading fixed before the runs: D = <EJs + mu / (2 J^2)> over the last 20 % of cycles, minus the growth of the
# centre-of-mass motion since cycles 2 - 21 (dE = <EJa - EJi>, dJ = <dJc>): D_corr = D - dE + (mu / n^3) dJ; level E_rule = D + (mu / n^3) MS1 <Phi1> / 2 pi (1068).
# python3 ana1097.py;  env REF = directory with the extracted runs of 1096 (2P3/2 and 2P1/2 at H 0.005);  RUNS overrides out/runs.
import os, math, json, numpy as np
from mpmath import mp, mpf, sqrt as ms
mp.dps = 30; D = os.path.dirname(os.path.abspath(__file__)); R_ = os.environ.get('RUNS', os.path.join(D, 'out', 'runs')); REF = os.environ['REF']
PJ = json.load(open(os.path.join(D, '..', 'section-1096', 'out', 'pred1096b.json'))); H = {}; pr = lambda s: print(s, flush=True)
mu = 1836.15267343 / 1837.15267343; C = 137.0; s2 = (137 / 137.035999177) ** 2; HA = 6.579683920502e9 * s2; a_e = 2.00231930436 / 2 - 1; EV = 27.211386245981 / 6.579683920502e9 * 1e6
al = 1 / mpf(137); ES = lambda Jr, L: mpf(mu) * 137 ** 2 * ((1 + al ** 2 / (Jr + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5) - 1)
DIR = {2: float(ES(0, 2) - ES(1, 1)) * HA, 3: float(ES(0, 3) - ES(1, 2)) * HA}
AE = lambda n, L, s: HA * s * a_e * mu / (n ** 3 * C ** 2 * L * (L - s))
def PR(n, L, m1): M1, G1 = 1836.15267343, 5.5856946893; MT = M1 + 1; return HA * mu ** 2 / (n ** 3 * L ** 2 * C ** 2) * m1 * ((G1 / 2 - .5) / MT + (G1 / 2) * M1 / MT) / M1
def read(d, nm, n, L, s):
    ls = open(os.path.join(d, nm + '.txt')).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; m1 = float([l for l in ls if l.startswith('# 871')][0].split(' MS1 ')[1].split()[0])
    c = {k: np.array(v) for k, v in zip(hd, zip(*[[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]))}; m = len(c['t']); w, v, b = slice(int(.8 * m), m), slice(int(.6 * m), int(.8 * m)), slice(2, 22)
    J = c['J_tot']; Dq = c['EJs'] + mu / (2 * J * J); ec = c['EJa'] - c['EJi']; dE = ec[w].mean() - ec[b].mean(); dJ = c['dJc'][w].mean() - c['dJc'][b].mean(); ph = m1 * c['Phi1'][w].mean() / (2 * math.pi)
    cm = HA * (dE - mu / n ** 3 * dJ); raw = HA * (Dq[w].mean() + mu / n ** 3 * ph)
    return dict(raw=raw, cor=raw - cm, cm=cm, L=c['L'][w].mean() - L, J=J[w].mean() - n - ph - AE(n, L, s) / HA * n ** 3 / mu, pr=PR(n, L, m1), m=m,
                ok=ls[-1].startswith('# END') and not any('STOP' in l for l in ls) and abs(c['L'][w].mean() - c['L'][v].mean()) <= 3e-6 and abs(J[w].mean() - J[v].mean()) <= 1e-6)
CH, KS = ('F0', 'F1'), (('k05', '0.5'), ('k10', '1.0')); X = {}
for ch in CH:
    for k, _ in KS:
        X['3D3', ch, k] = read(R_, f'H3_P_F_H_{ch}_n3_L4_q10_{k}', 3, 2., -.5); X['3D5', ch, k] = read(R_, f'H5_P_F_H_{ch}_n3_L6_q10_{k}', 3, 3., .5); X['2P1', ch, k] = read(R_, f'H2_P_F_H_{ch}_n2_L2_q10_{k}', 2, 1., -.5)
        X['2P1o', ch, k] = read(REF, f'G5_A_P_F_H_{ch}_n2_L2_q10_{k}', 2, 1., -.5); X['2P3o', ch, k] = read(REF, f'G5_D_P_F_H_{ch}_n2_L4_q10_{k}', 2, 2., .5)
NEW = [k for k in X if k[0] in ('3D3', '3D5', '2P1')]; H['h'] = all(X[k]['ok'] for k in NEW); H['l'] = H['d'] = H['r'] = H['s'] = H['h']
pr('=== H1097h, H1097l: punkt blokady (bieg / prognoza; J bez fazy protonu i a_e) ===')
for q in NEW:
    n = int(q[0][0]); p = PJ[f"{n}_0.0005_{dict(KS)[q[2]]}"]; Lp, Jp = (p['yc'], p['yc']) if q[0] == '3D5' else (p['L'], p['J']); x = X[q]; ok = abs(x['L'] - Lp) <= (1.5e-5 if n == 3 else 3e-6) and abs(x['J'] - Jp) <= 1e-6; H['l'] &= ok
    pr(f"  {' '.join(q)}: L {x['L']:+.4e} / {Lp:+.4e} | J {x['J']:+.4e} / {Jp:+.4e} {'T' if ok else 'N'} | ruch atomu w D {x['cm']:+.4f} MHz | {'ust.' if x['ok'] else 'NIEUSTALONY'} ({x['m']} cykli)")
def dev(u, d, ch, n, key):
    v = [X[u, ch, k][key] - X[d, ch, k][key] - DIR[n] - X[u, ch, k]['pr'] + X[d, ch, k]['pr'] for k, _ in KS]; return v + [2 * v[0] - v[1]]
def tot(n, u, d, ch, z): L = {2: (2., 1.), 3: (3., 2.)}[n]; return DIR[n] + AE(n, L[0], .5) - AE(n, L[1], -.5) + X[u, ch, 'k05']['pr'] - X[d, ch, 'k05']['pr'] + z
PP = {n: [PJ[f'{n}_0.0005_0.5']['tot'], PJ[f'{n}_0.0005_1.0']['tot'], PJ[f'{n}_0.0005_k0']] for n in (2, 3)}; fm = lambda v, p=3: ' / '.join(f'{x:+.{p}f}' for x in v)
def rep(n, u, d, key):
    e = [tot(n, u, d, ch, dev(u, d, ch, n, key)[2]) for ch in CH]; e.append(np.mean(e))
    for nm, t in zip(('F0', 'F1', 'srednia F'), e): pr(f"    {nm}: {t:.3f} MHz = {29979.2458 / t:.5f} cm = {t * EV:.5f} ueV")
    return e[2]
pr('=== H1097d (GLOWNA D): 3D5/2 - 3D3/2, odchylka od Diraca + a_e + protonu [MHz], k 0,5 / 1 / -> 0 ===')
for ch in CH:
    o = dev('3D5', '3D3', ch, 3, 'cor'); ok = all(abs(o[i] - PP[3][i]) <= (.05, .05, .08)[i] for i in range(3)); H['d'] &= ok; pr(f"  {ch}: {fm(o)} | prognoza {fm(PP[3])} | roznica {fm([a - b for a, b in zip(o, PP[3])])} {'T' if ok else 'N'} | surowy {fm(dev('3D5', '3D3', ch, 3, 'raw'))}")
m = rep(3, '3D5', '3D3', 'cor'); dae = DIR[3] + AE(3, 3., .5) - AE(3, 2., -.5); pr(f"    Dirac + a_e {dae:.3f} MHz; srednia F / (Dirac + a_e) - 1 = {m / dae - 1:+.2e}")
pr('=== H1097r (GLOWNA R): 2P3/2 - 2P1/2 przy H 0,0025 [MHz] ===')
for ch in CH:
    w = dev('2P3o', '2P1', ch, 2, 'raw'); o = dev('2P3o', '2P1', ch, 2, 'cor'); z = dev('2P3o', '2P1o', ch, 2, 'cor'); a = all(abs(w[i] - PP[2][i]) <= (.1, .1, .2)[i] for i in range(3)); b = all(abs(o[i] - z[i]) <= .03 for i in (0, 1)); H['r'] &= a and b
    pr(f"  {ch}: SUROWY {fm(w)} | prognoza {fm(PP[2])} | roznica {fm([x - y for x, y in zip(w, PP[2])])} {'T' if a else 'N'} || poprawiony H 0,0025 {fm(o)} | H 0,005 {fm(z)} {'T' if b else 'N'} | surowy H 0,005 {fm(dev('2P3o', '2P1o', ch, 2, 'raw'))}")
pr('  odczyt poprawiony, H 0,0025:'); m = rep(2, '2P3o', '2P1', 'cor'); pr(f"    wobec pomiaru 10 969,045(15) MHz (Hagley, Pipkin 1994): {m - 10969.045:+.3f} MHz ({m / 10969.045 - 1:+.2e})")
pr('=== H1097s: ruch atomu w D 2P1/2 [MHz] przy H 0,0025 (prognoza -0,043 +- 0,020) i H 0,005 ===')
for ch in CH:
    for k, _ in KS: x = X['2P1', ch, k]['cm']; ok = abs(x + .043) <= .02; H['s'] &= ok; pr(f"  {ch} {k}: {x:+.4f} {'T' if ok else 'N'} | {X['2P1o', ch, k]['cm']:+.4f}")
pr('=== WERDYKTY ===')
for k in 'hldrs': pr(f"H1097{k}: {'TAK' if H[k] else 'NIE'}")
