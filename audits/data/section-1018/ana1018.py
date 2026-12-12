# Audit 1018: analysis (written before results).  Reads out/runs/*.txt (or runs/runs1018.tar.xz unpacked into out/).
# d = -(circular mean of remainder(slip + pi, 2 pi)) over the last 20 % of periods; SLIP = pi - d (1017 convention).
import os, sys, math, glob, filecmp
D = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(D, 'out', 'runs')
TOR = ['t01', 't02', 't11']; TNAME = {'t01': '(n_r, m) (0, 1)', 't02': '(0, 2)', 't11': '(1, 1)'}
KT = ['10', '30', '100', '300', '1000']; GT = ['0.1', '0.03', '0.01']
GATE, CONV = 1e-3, 3e-4
def load(name):
    p = os.path.join(R, name + '.txt')
    if not os.path.exists(p): return None
    rows = [l.split() for l in open(p) if l.strip() and not l.startswith('#')]
    if not rows: return None
    sl = [float(r[4]) for r in rows]; n = len(sl); tail = sl[n - max(1, n // 5):]
    w = [math.remainder(s + math.pi, 2 * math.pi) for s in tail]
    cm = math.atan2(sum(math.sin(x) for x in w), sum(math.cos(x) for x in w))
    sd = math.sqrt(sum(math.remainder(x - cm, 2 * math.pi) ** 2 for x in w) / len(w))
    jr, L = float(rows[-1][2]), float(rows[-1][3])
    return dict(d=-cm, sd=sd, n=n, jr=jr, L=L)
def pr(s): print(s)
# K
pr('=== H1018k: K = archiwum 748 (slip_k10_Jr0.5_L1.0) bajt w bajt ===')
arch = os.path.join(D, '..', 'section-748', 'out', 'slip', 'slip_k10_Jr0.5_L1.0.txt')
k_ok = os.path.exists(os.path.join(R, 'K.txt')) and filecmp.cmp(os.path.join(R, 'K.txt'), arch, shallow=False)
pr('  K: %s' % ('IDENT' if k_ok else 'ROZNY / brak')); pr('H1018k: %s' % ('TAK' if k_ok else 'NIE'))
# G table
pr('=== siatka G: d [rad] (rozrzut) per torus; d > 0 -> poslizg mniejszy od pi, L za duze o d / 2 pi ===')
G = {}
for g in GT:
    for k in KT:
        for t in TOR:
            G[(k, g, t)] = load('G_k%s_g%s_%s' % (k, g, t))
for g in GT:
    pr('  Gamma T %s:' % g)
    for k in KT:
        cells = []
        for t in TOR:
            r = G[(k, g, t)]
            cells.append('%s %s' % (t, 'brak' if r is None else '%+.5f (%.5f) N %d J_r %.5f L %.5f' % (r['d'], r['sd'], r['n'], r['jr'], r['L'])))
        pr('    kappa T %5s: %s' % (k, ' | '.join(cells)))
# best point
pr('=== H1018g (GLOWNA): punkt z |d| <= 1e-3 i rozrzutem <= 1e-3 na wszystkich trzech torusach ===')
cand = []
for g in GT:
    for k in KT:
        rs = [G[(k, g, t)] for t in TOR]
        if any(r is None for r in rs): continue
        cand.append((max(abs(r['d']) for r in rs), float(k), -float(g), k, g, max(r['sd'] for r in rs)))
cand.sort(key=lambda c: (round(c[0], 5), c[1], c[2]))
gpass = [c for c in cand if c[0] <= GATE and c[5] <= GATE]
for c in cand[:5]: pr('  max|d| %.5f rozrzut %.5f -- kappa T %s Gamma T %s' % (c[0], c[5], c[3], c[4]))
pr('  spelniajace bramke: %s' % (', '.join('(%s, %s)' % (c[3], c[4]) for c in gpass) or 'brak'))
pr('H1018g (GLOWNA): %s' % ('TAK' if gpass else 'NIE'))
best = cand[0] if cand else None
if best: pr('  punkt wybrany do C: kappa T %s Gamma T %s' % (best[3], best[4]))
# C
pr('=== H1018c: zbieznosc w punkcie wybranym (C1 STEPS x 2, C2 NRMAX 24 MMAX 12): |d(C) - d(G)| <= 3e-4 ===')
cok = None
if best:
    k, g = best[3], best[4]; cok = True; any_c = False
    for t in TOR:
        r0 = G[(k, g, t)]
        for c in ['C1', 'C2']:
            r = load('%s_k%s_g%s_%s' % (c, k, g, t))
            if r is None: pr('  %s %s: brak' % (c, t)); cok = False; continue
            any_c = True; dd = r['d'] - r0['d']; cok = cok and abs(dd) <= CONV
            pr('  %s %s: d %+.5f wobec %+.5f -> roznica %+.2e' % (c, t, r['d'], r0['d'], dd))
    if not any_c: cok = None
pr('H1018c: %s' % ({True: 'TAK', False: 'NIE', None: 'brak biegow C'}[cok]))
# r: fit d = a / kT + b on kT >= 30
pr('=== H1018r (raport): d = a / (kappa T) + b na kappa T >= 30 ===')
for g in GT:
    for t in TOR:
        pts = [(1 / float(k), G[(k, g, t)]['d']) for k in KT if float(k) >= 30 and G[(k, g, t)] is not None]
        if len(pts) < 2: pr('  Gamma T %s %s: za malo punktow' % (g, t)); continue
        n = len(pts); sx = sum(p[0] for p in pts); sy = sum(p[1] for p in pts); sxx = sum(p[0] ** 2 for p in pts); sxy = sum(p[0] * p[1] for p in pts)
        a = (n * sxy - sx * sy) / (n * sxx - sx * sx); b = (sy - a * sx) / n
        res = max(abs(p[1] - (a / 1 * p[0] + b)) for p in pts)
        pr('  Gamma T %-4s %s: a %+.4f b %+.6f (max reszta %.1e)  b / (Gamma T) %+.4f' % (g, t, a, b, res, b / float(g)))
pr('=== przeniesienie na L (1017: dL = d / 2 pi, jednakowe w kanalach Z, F0, F1, p-Ps, o-Ps) ===')
if best:
    for t in TOR:
        r = G[(best[3], best[4], t)]; pr('  %s %s: dL %+.6f hbar' % (t, TNAME[t], r['d'] / (2 * math.pi)))
