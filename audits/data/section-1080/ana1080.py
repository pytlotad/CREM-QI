# Audit 1080: rules H1080h, k, p, w (pre-registered in prereg1080.txt).  Level from the cycle time mean EJa (local1080 EAVG 1) vs the event
# readout Eev (archives runs1076 = H 0.005, runs1078 = H 0.0025); windows 30-100 %, R_ref at window J, L (as levf in ../section-1076/ana1076.py).
import os, math, tarfile, numpy as np
D1080 = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(D1080, '..', 'section-1072', 'ana1072.py')).read(); src = src[:src.index('K3, K8 =')]
__file__ = os.path.join(D1080, '..', 'section-1072', 'ana1072.py'); exec(src); D = D1080
O = os.path.join(D, 'out', 'runs')
def tarlines(sec, name):
    with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz')) as t:
        return t.extractfile(f'runs/{name}.txt').read().decode().splitlines()
def levc(lines, col):
    h, c, st = load(lines); M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; E_ = c[col]
    ok = np.isfinite(E_) & np.isfinite(c['J_tot']); last = int(np.where(ok)[0][-1]) + 1 if ok.any() else 0; w = []
    for i in range(3, 10):
        a, b = i * last // 10, (i + 1) * last // 10; J = c['J_tot'][a:b].mean(); E = E_[a:b].mean(); L = c['L'][a:b].mean()
        w.append(E + mu / (2 * J * J) - Rref(mu, M, h['C'], J, L))
    w = np.array(w)
    return dict(R=w.mean(), sR=w.std(ddof=1) / math.sqrt(7), w=w, st=st, ncyc=last, mu=mu, C=h['C'], L=c['L'][3 * last // 10:last].mean())
def same(new, old):   # all rows except EJa column and the 1080 / column headers
    a = [l for l in new if not l.startswith('# 1080') and not l.startswith('# k t')]; a = [l if l.startswith('#') else l.rsplit(' ', 1)[0] for l in a]
    b = [l for l in old if not l.startswith('# k t')]; return a == b
OR = ((3, 3.0), (3, 2.5), (3, 2.0), (3, 1.5), (2, 2.0), (2, 1.5), (2, 1.0)); RES = {}; okh = True
pr('=== per orbita: R z EJa (srednia po cyklu) i z Eev (zdarzenie), H i H/2 ===')
for n, L in OR:
    for tag, sec, pre in (('H', 1076, 'F'), ('H/2', 1078, 'H')):
        nm = f"{'A' if tag == 'H' else 'B'}_n{n}_L{int(2 * L)}"; new = open(os.path.join(O, nm + '.txt')).read().splitlines(); old = tarlines(sec, f'{pre}_n{n}_L{int(2 * L)}')
        a, e = levc(new, 'EJa'), levc(new, 'EJ'); idt = same(new, old); ok = not a['st'] and a['ncyc'] >= 100 and idt; okh &= ok
        RES[(n, L, tag)] = dict(a=a, e=e)
        pr(f"  n {n} L {L} {tag:3s}: R_a {MHZ(a['R']):+9.3f} +- {MHZ(a['sR']):.3f} MHz ({MZ2E(MHZ(a['R'])):+.4f} ueV) | R_Eev {MHZ(e['R']):+9.3f} +- {MHZ(e['sR']):.3f} |"
           f" dryf EJa okno 4->10 {MHZ(a['w'][-1] - a['w'][0]):+.3f} MHz | cykle {a['ncyc']} | st {a['st']} | ident {idt} {'T' if ok else 'N'}")
pr(f"H1080h: {'TAK' if okh else 'NIE'}")
pr('=== H1080k (GLOWNA K): |R_a(H) - R_a(H/2)| <= max(2, 3 sigma) ===')
okk = True
for n, L in OR:
    x, y = RES[(n, L, 'H')]['a'], RES[(n, L, 'H/2')]['a']; d, s = MHZ(x['R'] - y['R']), MHZ(math.hypot(x['sR'], y['sR'])); ok = abs(d) <= max(2, 3 * s); okk &= ok
    xe, ye = RES[(n, L, 'H')]['e'], RES[(n, L, 'H/2')]['e']
    pr(f"  n {n} L {L}: EJa {d:+8.3f} +- {s:.3f} MHz {'T' if ok else 'N'} | (Eev {MHZ(xe['R'] - ye['R']):+8.3f} +- {MHZ(math.hypot(xe['sR'], ye['sR'])):.3f})")
pr(f"H1080k: {'TAK' if okk else 'NIE'}")
pr('=== H1080p (GLOWNA P): pasmo R_a(H/2) <= 5 MHz ===')
v = [MHZ(RES[(n, L, 'H/2')]['a']['R']) for n, L in OR]; sp = max(v) - min(v); okp = sp <= 5
pr('  ' + ' | '.join(f"n{n} L{L} {x:+.2f}" for (n, L), x in zip(OR, v)) + f" | pasmo {sp:.3f} MHz"); pr(f"H1080p: {'TAK' if okp else 'NIE'}")
pr('=== H1080w: mediana sR_a / sR_Eev (H/2, 5 eliptycznych) <= 1/3 ===')
q = [RES[(n, L, 'H/2')]['a']['sR'] / RES[(n, L, 'H/2')]['e']['sR'] for n, L in OR if L < n]; okw = float(np.median(q)) <= 1 / 3
pr('  ilorazy ' + ' '.join(f'{x:.3f}' for x in q) + f' | mediana {np.median(q):.3f}'); pr(f"H1080w: {'TAK' if okw else 'NIE'}")
pr('=== RAPORT ===')
mu = RES[(3, 3.0, 'H')]['a']['mu']; C = RES[(3, 3.0, 'H')]['a']['C']; pr(f"  mu/C^4 = {MHZ(mu / C ** 4):.3f} MHz")
for tag in ('H', 'H/2'):
    for nn in (3, 2):
        v = [MHZ(RES[(n, L, tag)]['a']['R']) for n, L in OR if n == nn]; pr(f"  {tag:3s} n {nn}: R_a " + ' / '.join(f'{x:+.3f}' for x in v) + f" | pasmo {max(v) - min(v):.3f} MHz")
pr('=== WERDYKTY ===')
for k, v in (('h', okh), ('k', okk), ('p', okp), ('w', okw)): pr(f"H1080{k}: {'TAK' if v else 'NIE'}")
