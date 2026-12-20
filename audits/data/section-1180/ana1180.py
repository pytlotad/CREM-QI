# Audit 1180: analysis (written before results).  d and scatter exactly as ana1018 (last 20 % of periods, circular mean of
# remainder(slip + pi, 2 pi); d = -mean).  Reads out/runs/*.txt; control K vs archive 1018 (unpacked by the caller into ARCH).
import os, sys, math, filecmp
D = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(D, 'out', 'runs')
ARCH = os.environ.get('ARCH', '')
TOR = ['t01', 't02', 't11']; KT = ['10', '30', '100']; GT = ['0.003', '0.01']; GATE = 1e-3
OUT = []
def P(s): OUT.append(s); print(s)
def load(name):
    p = os.path.join(R, name + '.txt')
    if not os.path.exists(p): return None
    rows = [l.split() for l in open(p) if l.strip() and not l.startswith('#')]
    if not rows: return None
    sl = [float(r[4]) for r in rows]; n = len(sl); tail = sl[n - max(1, n // 5):]
    w = [math.remainder(s + math.pi, 2 * math.pi) for s in tail]
    cm = math.atan2(sum(math.sin(x) for x in w), sum(math.cos(x) for x in w))
    sd = math.sqrt(sum(math.remainder(x - cm, 2 * math.pi) ** 2 for x in w) / len(w))
    return dict(d=-cm, sd=sd, n=n, jr=float(rows[-1][2]), L=float(rows[-1][3]))
P('=== H1180k: K (BRANCH 0) = archiwum 1018 G_k30_g0.01_t11 bajt w bajt ===')
a = os.path.join(ARCH, 'G_k30_g0.01_t11.txt'); k = os.path.join(R, 'K_k30_g0.01_t11.txt')
kok = os.path.exists(a) and os.path.exists(k) and filecmp.cmp(a, k, shallow=False)
P('H1180k: %s' % ('TAK' if kok else 'NIE'))
P('=== siatka B (BRANCH 1): d [rad] (rozrzut); d > 0 -> poslizg mniejszy od pi; L przesuniete o -d/2pi (1017) ===')
B = {}
for g in GT:
    P('  Gamma T %s:' % g)
    for kk in KT:
        cells = []
        for t in TOR:
            r = B[(kk, g, t)] = load('B_k%s_g%s_%s' % (kk, g, t))
            cells.append('%s %s' % (t, 'brak' if r is None else '%+.5f (%.5f) N %d J_r %.5f L %.5f' % (r['d'], r['sd'], r['n'], r['jr'], r['L'])))
        P('    kappa T %4s: %s' % (kk, ' | '.join(cells)))
P('=== F (BRANCH 0, kappa T 30, Gamma T 0.003): odniesienie przy nowym Gamma ===')
for t in TOR:
    r = load('F_k30_g0.003_%s' % t); P('  %s %s' % (t, 'brak' if r is None else '%+.5f (%.5f)' % (r['d'], r['sd'])))
P('=== H1180n: t11 z BRANCH 1 przy kappa T 30 i 100 (Gamma T 0.01, 0.003): |d| <= 0.05 (brak zatrzasku 0.36-0.40 z 1018) ===')
nn = [B[(kk, g, 't11')] for kk in ['30', '100'] for g in GT]
nok = all(r is not None and abs(r['d']) <= 0.05 for r in nn)
P('H1180n: %s' % ('TAK' if nok else 'NIE'))
P('=== H1180g (GLOWNA): punkt z |d| <= 1e-3 i rozrzutem <= 1e-3 na wszystkich trzech torusach (BRANCH 1) ===')
cand = []
for g in GT:
    for kk in KT:
        rs = [B[(kk, g, t)] for t in TOR]
        if any(r is None for r in rs): continue
        cand.append((max(abs(r['d']) for r in rs), max(r['sd'] for r in rs), kk, g))
cand.sort()
for c in cand[:6]: P('  max|d| %.5f max rozrzut %.5f -- kappa T %s Gamma T %s' % c)
gp = [c for c in cand if c[0] <= GATE and c[1] <= GATE]
P('  spelniajace: %s' % (', '.join('(%s, %s)' % (c[2], c[3]) for c in gp) or 'brak'))
P('H1180g: %s' % ('TAK' if gp else 'NIE'))
P('=== przeniesienie na L (dL = d/2pi; jednakowe w kanalach H bez spinu, F = 0, F = 1, p-Ps, o-Ps -- ruch wzgledny bez spinu) ===')
if cand:
    kk, g = cand[0][2], cand[0][3]
    for t in TOR: P('  najlepszy punkt (%s, %s) %s: dL %+.6f hbar' % (kk, g, t, B[(kk, g, t)]['d'] / (2 * math.pi)))
open(os.path.join(D, 'out', 'ana1180.txt'), 'w').write('\n'.join(OUT) + '\n')
