# Audit 1129: n = 3 levels (variant b) vs Sommerfeld (k = L) + PR + recoil -mu^2 alpha^2 / (8 M n^4); reading of 1128 (k = mu / n^3).  RUNS=<out/runs> python3 -B ana1129.py
import os, math, numpy as np
D0 = os.path.dirname(os.path.abspath(__file__))
p = os.path.join(D0, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; os.environ.setdefault('A11', ''); exec(s[s.index('import os'):s.index('# (1) shift runs')])
RUNS = os.environ['RUNS']; pr = lambda t: print(t, flush=True); MHZ = 4.135667696e-3; M1 = 1836.15267343
def rdn(path, n, L0):
    c = cols(path); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = slice(2, 22); k = mu / n ** 3; dE, dJ = c['EJa'] - c['EJi'], c['dJc']; cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean())
    return dict(t=c['t'], x=c['L'] - c['Lcm'] - L0, dpr=c['dpr'], D=HA * (c['EJs'] + mu / (2 * J * J) + k * c['m1'] * c['Phi1'] / (2 * math.pi) - cm), pr=PR(n, L0, c['m1']), ok=c['ok'])
fine = lambda n, Jr, L: HA * float(ES(Jr, L) + mpf(mu) / (2 * n * n)); rec = lambda n: -HA * mu ** 2 / (M1 + 1) / (8 * n ** 4 * 137 ** 2)
H = {'h': True, 'r': True}; pr(f"odrzut n = 3: {rec(3):+.4f} MHz")
for nm, L, lab in (('T3S', 1., '3S1/2 (L 1, m_s +1/2)'), ('T3P1', 1., '3P1/2 (L 1, m_s -1/2)'), ('T3P3', 2., '3P3/2 (L 2, m_s +1/2)'), ('T3D3', 2., '3D3/2 (L 2, m_s -1/2)'), ('T3D5', 3., '3D5/2 (L 3, m_s +1/2)')):
    dv = {}
    for ch in ('F0', 'F1'):
        r = rdn(os.path.join(RUNS, f'{nm}_{ch}.txt'), 3, L); u = r['t'] > 1e4; X = [av(r, 'x', a, a + 1e4) for a in range(0, 50000, 10000)]
        dm = float(np.mean(((r['dpr'][u] + .5) % 1) - .5)); hold = r['ok'] and abs(X[4] - X[2]) <= 3e-4 and abs(dm) <= .05; H['h'] &= hold
        dv[ch] = av(r, 'D', 2e4, 5e4) - fine(3, 3 - L, L) - r['pr']
        pr(f"{lab} {ch}: ok {r['ok']}; x " + ' '.join(f"{v:+.2e}" for v in X) + f"; dpr (mod 1) {dm:+.4f}; trzyma {hold}; odchylka {dv[ch]:+.3f} MHz")
    m = (dv['F0'] + dv['F1']) / 2; res = m - rec(3); H['r'] &= abs(res) <= .2
    pr(f"   {lab}: srednia kanalow {m:+.3f} MHz = {m * MHZ:+.5f} ueV; po odrzucie {res:+.3f} MHz = {res * MHZ:+.5f} ueV")
for q in 'hr': pr(f"H1129{q}: {'TAK' if H[q] else 'NIE'}")
