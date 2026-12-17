# Audit 1103: rules H1103z, n, o, s (prereg1103.txt).  F=<compiled ../section-1102 force1102.cpp> python3 -B ana1103.py [DRY=1]
import os, math, numpy as np
from concurrent.futures import ThreadPoolExecutor
D3 = os.path.dirname(os.path.abspath(__file__)); P = os.path.join(D3, '..', 'section-1102', 'ana1102.py'); s = open(P).read(); __file__ = P; exec(s[:s.index('if DRY:')]); H = {}; t0 = TAU / 10
# (1) ring with a fixed pattern n theta: closed system (theta, K = (1 - I) J, phi, I) and open system (prototype)
def ring(closed, U, J0, n=2, laps=400):
    w = lambda J: mu / J ** 3; H0 = lambda J: -mu / (2 * J * J)
    def f(y):
        th, K, ph, I = y; J = K / (1 - I); sD = math.sin(n * th - ph); td = w(J) / (1 - I); return np.array([td, U * n * sD, J * td, -U * sD if closed else 0.])
    y = np.array([0., J0, -.5, 0.]); h = .05; Dm = []; Js = []; E = []
    for i in range(int(laps * 2 * math.pi * n ** 3 / mu / h)):
        J = y[1] / (1 - y[3]); Dl = n * y[0] - y[2]; Dm.append(Dl); Js.append(J); E.append(H0(J) + U * math.cos(Dl)); a = f(y); b = f(y + h / 2 * a); c = f(y + h / 2 * b); d = f(y + h * c); y = y + h / 6 * (a + 2 * b + 2 * c + d)
    return np.ptp(Dm) / (2 * math.pi), min(Js), max(Js), max(abs(np.array(E) - E[0]))
# (2) lap map with memory; closed: torque U sin D (grad S - J) with grad S = Im(Z'/Z), open: U sin D grad S
def mem(n, g, U, t, closed, N=100):
    Tn = 2 * math.pi * n ** 3 / mu; K = int(t / Tn); J = n + np.linspace(-.45, .45, N); J0 = J.copy(); Z = np.zeros(N, complex); Y = Z.copy(); q = math.exp(-g * Tn); S = np.zeros(N); m = 0
    for k in range(K):
        e = np.exp(-2j * np.pi * J); Y = (q * Y + J) * e; Z = (q * Z + 1) * e; A = np.abs(Z); ok = A > 1e-9; B = np.where(ok, Z, 1); gS = np.where(ok, (Y / B).real, J); J = J + Tn * U * np.where(ok, Z.imag / np.abs(B), 0) * (gS - J if closed else gS)
        if k >= .9 * K: S += J; m += 1
    return float(np.mean(np.abs(S / m - n) <= .01)), float(np.median(np.abs(S / m - J0)))
lp = 5 if DRY else 400
for c in (True, False): r = ring(c, 1e-3, 2.1, laps=lp); pr(f"pierscien n 2, U0 1e-3, J0 2,1, {'DOMKNIETY' if c else 'OTWARTY  '}: zakres D / 2 pi {r[0]:.2f}, J {r[1]:.4f} - {r[2]:.4f}, max |H0 + V - start| {r[3]:.1e} Ha"); H['c' if c else 'u'] = r
H['z'] = H['c'][3] <= 1e-9 and H['c'][0] > 5 and H['u'][0] < 1 and H['u'][3] > 1e-5
if DRY: pr(mem(2, GA, 1e-3, 3e4, True)); pr(mem(2, GA, 1e-3, 3e4, False)); raise SystemExit
R = {}
with ThreadPoolExecutor(4) as ex: q = {(n, c): ex.submit(mem, n, g, 2e-7, t0, c) for n, g in ((1, 0.), (2, GA)) for c in (True, False)}; R = {k: v.result() for k, v in q.items()}
for (n, c), v in R.items(): pr(f"mapa n {n} U0 2e-7 {'DOMKNIETY' if c else 'OTWARTY  '}: wychwyt {v[0]:.3f}, mediana |J_konc - J_start| {v[1]:.2e}")
H['n'] = all(R[n, True][0] <= .05 and R[n, False][0] >= .95 for n in (1, 2))
# (3) 2P line at W 0.25: mech + V_psi; chi powerless
def lk(U, g, W, L0):
    src = s[s.index('def lock(a):'):s.index('def mp_(')].replace('1 + 3.1e-8 - (.04 * g if form == 0 else 0)', repr(L0)); ns = dict(globals()); exec(src, ns); return ns['lock']((1, U, U, g, W))
L = 1.; U = 2e-7
for g in (1e-5, 1e-6, 1e-7, 3e-8, GA):
    r = lk(U, g, .25, L); L = 1 + r['L']; V = -HA * U * (r['c'][0] - 1); pr(f"2P W 0,25 U0 2e-7 GAM {g:.2e}: {'blokada' if r['ok'] else 'BRAK'} L - 1 {r['L']:+.3e} krok {r['r']:+.0e} | mech {r['dev']:+.2e} + V_psi {V:+.2e} = {r['dev'] + V:+.2e} MHz")
H['o'] = r['ok'] and abs(r['dev'] + V) <= .015
# (4) S states: 1 - <cos D_psi> on the Kepler ellipse J = n, L = 1/2 (no field force)
def geo(a):
    n, L0, W = a; T_ = 2 * math.pi * n ** 3 / mu; e = math.sqrt(1 - (L0 / n) ** 2); x = [n, L0, mu, 137, 0, 0, W, W / 10, 1e-5, .3 * T_, math.ceil(n * n / mu * (1 + e) + 3 * W + 1), .00125, 0, -1e-30, -1e-30]
    o = subprocess.run([os.environ['F']] + [repr(float(z)) for z in x] + ['2', '1', '1', '1'], capture_output=True, text=True, env={**os.environ, 'RCOR': '0', 'FORM': '1'}).stdout.splitlines(); t = [l for l in o if l[0].isdigit()][-1].split(); return 1 - float([l for l in o if l.startswith('COS')][0].split()[1]), float(t[2]) - n
js = [(n, .5, W) for W in (.25, .1, .05) for n in (1, 2)] + [(2, 1., .1)]
with ThreadPoolExecutor(3) as ex: X = dict(zip(js, ex.map(geo, js)))
for k, v in X.items(): pr(f"geometria n {k[0]} L {k[1]} W {k[2]}: 1 - <cos D_psi> {v[0]:.3e}  (J - n {v[1]:+.1e})")
sh = {W: HA * U * (X[1, .5, W][0] - X[2, .5, W][0]) for W in (.25, .1, .05)}
for W, v in sh.items(): pr(f"1S-2S: przesuniecie od V_psi przy U0 2e-7, W {W}: {v:+.3e} MHz = {v * 4.135667696e-3:+.2e} ueV")
H['s'] = abs(sh[.25]) <= 1
for q in 'znos': pr(f"H1103{q}: {'TAK' if H[q] else 'NIE'}")
