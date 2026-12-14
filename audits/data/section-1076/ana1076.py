# Audit 1076: rules H1076h, d, e, n (pre-registered in prereg1076.txt).  Pure MODE 1 runs (KAPPA 0, KAPR 0); windows 30-100 %; R_ref at window J, L.
import os, math, numpy as np
D1076 = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(D1076, '..', 'section-1072', 'ana1072.py')).read(); src = src[:src.index('K3, K8 =')]
__file__ = os.path.join(D1076, '..', 'section-1072', 'ana1072.py'); exec(src); D = D1076
O = os.path.join(D, 'out', 'runs')
def levf(name, Li):
    h, c, st = load(open(os.path.join(O, name + '.txt')).read().splitlines()); M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M
    ok = np.isfinite(c['EJ']) & np.isfinite(c['J_tot']); last = int(np.where(ok)[0][-1]) + 1 if ok.any() else 0; w = []; wn = []
    for i in range(3, 10):
        a, b = i * last // 10, (i + 1) * last // 10; J = c['J_tot'][a:b].mean(); E = c['EJ'][a:b].mean(); L = c['L'][a:b].mean()
        w.append(E + mu / (2 * J * J) - Rref(mu, M, h['C'], J, L)); wn.append(E + mu / (2 * J * J) - Rref(mu, M, h['C'], J, Li))
    w, wn = np.array(w), np.array(wn); s = math.sqrt(7)
    return dict(R=w.mean(), sR=w.std(ddof=1) / s, Rn=wn.mean(), sRn=wn.std(ddof=1) / s, st=st, ncyc=last, J=c['J_tot'][3 * last // 10:last].mean(),
                L=c['L'][3 * last // 10:last].mean(), dE=c['EJ'][last - 1] - c['EJ'][0] if last else float('nan'), E=c['EJ'][3 * last // 10:last].mean())
OR = ((3, 3.0), (3, 2.5), (3, 2.0), (3, 1.5), (2, 2.0), (2, 1.5), (2, 1.0)); RES = {}
pr('=== per orbita: R (R_ref przy J, L z okna) i R z L nominalnym ===')
okh = True
for n, L in OR:
    r = levf(f'F_n{n}_L{int(2 * L)}', L); RES[(n, L)] = r; e = math.sqrt(1 - (L / n) ** 2)
    ok = not r['st'] and r['ncyc'] >= 100 and abs(r['L'] / L - 1) <= 1e-2; okh &= ok
    pr(f"  n {n} L {L} e {e:.4f}: R {MHZ(r['R']):+9.3f} +- {MHZ(r['sR']):.3f} MHz ({MZ2E(MHZ(r['R'])):+.4f} ueV) | L nom. {MHZ(r['Rn']):+9.3f} +- {MHZ(r['sRn']):.3f} |"
       f" J - n {r['J'] - n:+.3e} | L - Lnom {r['L'] - L:+.3e} | dE/E {r['dE'] / r['E']:+.2e} | cykle {r['ncyc']} | st {r['st']} {'T' if ok else 'N'}")
pr(f"H1076h: {'TAK' if okh else 'NIE'}")
def dif(a, b): x, y = RES[a], RES[b]; return MHZ(x['R'] - y['R']), MHZ(math.hypot(x['sR'], y['sR']))
pr('=== H1076d (GLOWNA D) ===')
d, s = dif((3, 1.5), (3, 3.0)); okd = abs(d - 20.76) <= max(5, 3 * s); pr(f"  R(L 3/2) - R(L 3) {d:+.3f} +- {s:.3f} MHz (z blokada +20,76)"); pr(f"H1076d: {'TAK' if okd else 'NIE'}")
pr('=== H1076e ===')
seq = [MHZ(RES[(3, L)]['R']) for L in (3.0, 2.5, 2.0, 1.5)]; oke = all(b > a for a, b in zip(seq, seq[1:])); pr('  n 3 R: ' + ' / '.join(f'{x:+.3f}' for x in seq)); pr(f"H1076e: {'TAK' if oke else 'NIE'}")
pr('=== H1076n ===')
okn = True
for (a, b), ref in ((((2, 1.0), (2, 2.0)), -1.1), (((2, 1.5), (2, 2.0)), -13.5)):
    d, s = dif(a, b); ok = abs(d - ref) <= max(5, 3 * s); okn &= ok; pr(f"  R(L {a[1]}) - R(L {b[1]}) {d:+.3f} +- {s:.3f} MHz (1072 {ref:+.1f}) {'T' if ok else 'N'}")
pr(f"H1076n: {'TAK' if okn else 'NIE'}")
pr('=== RAPORT: wobec R z blokada (k -> 0, 1072 / 1073) ===')
LK = {(3, 3.0): 2.49, (3, 2.5): 8.74, (3, 2.0): 24.00, (3, 1.5): 23.25, (2, 2.0): 18.51, (2, 1.5): 4.95, (2, 1.0): 17.43}
for k, v in LK.items(): pr(f"  n {k[0]} L {k[1]}: bez pola {MHZ(RES[k]['R']):+.3f} | z blokada {v:+.2f} | roznica {MHZ(RES[k]['R']) - v:+.3f} MHz")
pr('=== WERDYKTY ===')
for k, v in (('h', okh), ('d', okd), ('e', oke), ('n', okn)): pr(f"H1076{k}: {'TAK' if v else 'NIE'}")
