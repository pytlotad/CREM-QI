# Audit 1099: rules H1099h, l, d, g, p (prereg1099.txt).  Reading of 1097 (read(): last 20 % of cycles, growth of the centre-of-mass motion since cycles 2 - 21 removed).
# Totals: anomalous part with mu^2 (1098) instead of mu.  REF1 = extracted runs of 1096, REF2 = extracted runs of 1097 (GAM 5e-4, 2P1/2 at H 0.0025);  RUNS overrides out/runs
import os, json
D99 = os.path.dirname(os.path.abspath(__file__)); P = os.path.join(D99, '..', 'section-1097', 'ana1097.py'); os.environ['REF'] = os.environ['REF1']; s = open(P).read(); __file__ = P
exec(s[:s.index("CH, KS = ")]); R_ = os.environ.get('RUNS', os.path.join(D99, 'out', 'runs')); PN = json.load(open(os.path.join(D99, 'out', 'pred1099.json'))); H = {}
CH = ('F0', 'F1'); KS = (('k05', '0.5'), ('k10', '1.0')); X = {}; fm = lambda v: ' / '.join(f'{x:+.3f}' for x in v)
for ch in CH:
    X['D', ch] = read(R_, f'G25_D_P_F_H_{ch}_n2_L4_q10_k05', 2, 2., .5); X['Do', ch] = read(REF, f'G5_D_P_F_H_{ch}_n2_L4_q10_k05', 2, 2., .5)
    for k, _ in KS: X['A', ch, k] = read(R_, f'G25_A_P_F_H_{ch}_n2_L2_q10_{k}', 2, 1., -.5); X['Ao', ch, k] = read(os.environ['REF2'], f'H2_P_F_H_{ch}_n2_L2_q10_{k}', 2, 1., -.5)
NEW = [k for k in X if k[0] in 'AD' and len(k[0]) == 1]; H['h'] = all(X[k]['ok'] for k in NEW); H['l'] = H['d'] = H['g'] = H['h']
pr('=== H1099h, H1099l: punkt blokady (bieg / prognoza; J bez fazy protonu i a_e) ===')
for q in NEW:
    p = PN['2_0.00025_' + (dict(KS)[q[2]] if q[0] == 'A' else '0.5')]; Lp, Jp = (p['L'], p['J']) if q[0] == 'A' else (p['yc'], p['yc']); x = X[q]; ok = abs(x['L'] - Lp) <= 3e-6 and abs(x['J'] - Jp) <= 1e-6; H['l'] &= ok
    pr(f"  {'2P1/2' if q[0] == 'A' else '2P3/2'} {' '.join(q[1:])}: L {x['L']:+.4e} / {Lp:+.4e} | J {x['J']:+.4e} / {Jp:+.4e} {'T' if ok else 'N'} | ruch atomu w D {x['cm']:+.4f} MHz | {'ust.' if x['ok'] else 'NIEUSTALONY'} ({x['m']} cykli)")
def dev(u, d, ch, key): v = [X[u, ch][key] - X[d, ch, k][key] - DIR[2] - X[u, ch]['pr'] + X[d, ch, k]['pr'] for k, _ in KS]; return v + [2 * v[0] - v[1]]
pp = [PN['2_0.00025_0.5']['tot'], PN['2_0.00025_1.0']['tot'], PN['2_0.00025_k0']]; po = PJ['2_0.0005_k0']; V = {}; W = {}
pr('=== H1099d (GLOWNA D), H1099g: odchylka 2P3/2 - 2P1/2 od Diraca + a_e + protonu [MHz], k 0,5 / 1 / -> 0 ===')
for ch in CH:
    v, o = dev('D', 'A', ch, 'cor'), dev('Do', 'Ao', ch, 'cor'); V[ch], W[ch] = v[2], o[2]; ok = all(abs(v[i] - pp[i]) <= (.06, .06, .1)[i] for i in range(3)); g = abs((o[2] - v[2]) - (po - pp[2])) <= .08; H['d'] &= ok; H['g'] &= g
    pr(f"  {ch}: {fm(v)} | prognoza {fm(pp)} | roznica {fm([a - b for a, b in zip(v, pp)])} {'T' if ok else 'N'} | surowy {fm(dev('D', 'A', ch, 'raw'))}")
    pr(f"      GAM 5e-4 (1097, H 0,0025) {fm(o)}; ubytek k -> 0 {o[2] - v[2]:+.3f} / prognoza {po - pp[2]:+.3f} {'T' if g else 'N'}")
DA = DIR[2] + (AE(2, 2., .5) - AE(2, 1., -.5)) * mu; HP = 10969.045
def rep(nm, z):
    e = [DA + X['D', c]['pr'] - X['A', c, 'k05']['pr'] + z[c] for c in CH]; e.append(sum(e) / 2)
    for n_, t in zip(('F0', 'F1', 'srednia F'), e): pr(f"  {nm} {n_}: {t:.3f} MHz = {29979.2458 / t:.5f} cm = {t * EV:.5f} ueV" + (f" | od pomiaru 10 969,045(15) (Hagley, Pipkin 1994) {t - HP:+.3f} MHz ({t / HP - 1:+.2e})" if n_[0] == 's' else ''))
    return e[2]
pr(f'=== H1099p: linia (Dirac + a_e z mu^2: {DA:.3f} MHz) ==='); m = rep('GAM 2,5e-4, k -> 0', V); m5 = rep('GAM 5e-4, k -> 0', W); m0 = rep('raport: GAM -> 0 liniowo', {c: 2 * V[c] - W[c] for c in CH})
H['p'] = H['h'] and abs(m - HP) <= .35 and abs(m - HP) < abs(m5 - HP)
pr('=== WERDYKTY ===')
for k in 'hldgp': pr(f"H1099{k}: {'TAK' if H[k] else 'NIE'}")
