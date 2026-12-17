# Audit 1100: rules H1100f, o, r, t, u, b (prereg1100.txt).  MEM=<compiled mem1100.cpp> R97=<runs1097>/runs R99=<runs1099>/runs python3 -B ana1100.py
import os, math, json, subprocess, sys, numpy as np
from concurrent.futures import ThreadPoolExecutor
from mpmath import mp, mpf, sqrt as ms
mp.dps = 30; D = os.path.dirname(os.path.abspath(__file__)); MEM = os.environ['MEM']; pr = lambda s: print(s, flush=True); H = {}
mu = 1836.15267343 / 1837.15267343; G = 2.00231930436; k2 = (G / 2 - .5) * mu + (G / 2) * (1 - mu); HA = 6.579683920502e9 * (137 / 137.035999177) ** 2; al = 1 / mpf(137); M = mpf(mu); AT = 2.4188843265864e-17; n, L0 = 2, 1; T = 2 * math.pi * 8 / mu
Dd = lambda J, L: float(HA * (M * 137 ** 2 * ((1 + al ** 2 / (mpf(J) - mpf(L) + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5) - 1) + M / (2 * mpf(J) ** 2)))
GA = AT / (2 * 1.600e-9); GM = GA / .94; GS = [5e-4, 2.5e-4, 1.25e-4, 1e-5, 1e-6, GA]; P96 = json.load(open(os.path.join(D, '..', 'section-1096', 'out', 'pred1096b.json'))); P99 = json.load(open(os.path.join(D, '..', 'section-1099', 'out', 'pred1099.json')))
def lock(a):
    g, k, env = a; f = g / 5e-4; s = (g / 1e-3) ** 2; x = [n - 4.5e-6 * f * f, L0 - 2e-5 * f, mu, 137, -.5, k2, 2, .2, g, .3 * T, math.ceil(4 / mu * (1 + math.sqrt(.75)) + 7), .005, 0, -2.001089234e-07 * k * s, -2.001089234e-06 * s]
    o = subprocess.run([env.get('EXE', MEM)] + [repr(float(z)) for z in x] + ['2', '1', '12', repr(1e-8 * f)], capture_output=True, text=True, check=True, env={**os.environ, 'RCOR': '0', **env}).stdout.splitlines()
    d = [[float(z) for z in l.split()[1:]] for l in o if l.startswith('DIP')]; t = [l for l in o if l[0].isdigit()][-1].split(); return dict(J=float(t[2]) - n, L=float(t[4]) - L0, D=float(t[8]) * HA, nxt=(float(t[10]), float(t[11])), dip=d)
jobs = [(g, k, {'DIPO': '1'} if k == .5 else {}) for g in GS for k in (.5, 1.)] + [(g, .5, {'FREE': '1'}) for g in GS] + [(5e-4, .5, {'FREE': '1', 'EXE': MEM + 'h'})]
with ThreadPoolExecutor(4) as ex: rs = list(ex.map(lock, jobs))
X = {(g, k): r for (g, k, e), r in zip(jobs, rs) if 'FREE' not in e}; F = {g: r for (g, k, e), r in zip(jobs, rs) if 'FREE' in e and 'EXE' not in e}; Fh = rs[-1]
pr('=== kontrola: suma zamknieta wobec modelu 1096 / 1099 (J - 2, L - 1) ===')
for g, P in ((5e-4, P96), (2.5e-4, P99), (1.25e-4, P99)):
    for k in (.5, 1.): q = P[f'2_{g}_{k}']; x = X[g, k]; pr(f"  GAM {g} k {k}: J {x['J']:+.4e} / {q['J']:+.4e}  L {x['L']:+.5e} / {q['L']:+.5e}  D {x['D']:+.4f} / {q['D']:+.4f} MHz")
pr('=== H1100f: podloga liczbowa D (orbita bez sil pol) ===')
H['f'] = abs(Fh['D']) <= abs(F[5e-4]['D']) / 8; pr(f"  krok RK 0,0025: {F[5e-4]['D']:+.5f} MHz; krok 0,00125: {Fh['D']:+.5f} MHz")
pr('=== H1100o (GLOWNA O): odchylka 2P3/2 - 2P1/2 [MHz] bez podlogi, k 0,5 / 1 / -> 0 ===')
dv = {}
for g in GS:
    c3 = (P96['2_0.0005_0.5']['c3']) * (g / 5e-4) ** 2; v = [c3 - (Dd(n + X[g, k]['J'], L0 + X[g, k]['L']) - Dd(n, L0)) - (X[g, k]['D'] - F[g]['D']) for k in (.5, 1.)]; v.append(2 * v[0] - v[1]); dv[g] = v
    pr(f"  GAM {g:.3e}: {v[0]:+.3e} / {v[1]:+.3e} / {v[2]:+.3e} | k -> 0 / GAM {v[2] / g:+.1f} | L - 1 {X[g, .5]['L']:+.3e} J - 2 {X[g, .5]['J']:+.3e} reszta {X[g, .5]['nxt']}")
H['o'] = all(abs(z) <= 1e-3 for z in dv[GA]); pr(f"  GAM z tempa modelu {GM:.3e}: k -> 0 {dv[GA][2] * GM / GA:+.2e} MHz (liniowo)")
pr('=== H1100r (GLOWNA R): swiecenie resztkowe |psi|^2 stanu 2P1/2 (elipsa), R = moc pola / moc Larmora, harmoniczne 1 - 8 ===')
def Rb(d):
    a = np.array(d)[:64]; z = [np.fft.fft(a[:, i]) / 64 for i in (1, 2, 3, 4)]; w = [h ** 4 for h in range(1, 9)]; S = lambda u, v: sum(c * (abs(u[h]) ** 2 + abs(v[h]) ** 2) for h, c in zip(range(1, 9), w)); return S(z[0], z[1]) / S(z[2], z[3])
RR = {g: Rb(X[g, .5]['dip']) for g in GS}
for g in GS: pr(f"  GAM {g:.3e}: R {RR[g]:.4e}  R / (GAM T / pi)^2 {RR[g] / (g * T / math.pi) ** 2:.4f}")
ex_ = math.log(RR[5e-4] / RR[1e-5]) / math.log(50); ex2 = math.log(RR[1e-5] / RR[GA]) / math.log(1e-5 / GA)
NR = lambda nn, c, m=1.: (2 / 3) * (1 / (nn ** 4)) ** 2 / (c ** 3 * (1 / nn ** 3)); AL = NR(2, 137); corr = RR[GA] * AL / (2 * GA)
H['r'] = abs(ex_ - 2) <= .1 and abs(ex2 - 2) <= .1 and corr <= 1e-6; pr(f"  wykladnik 5e-4 -> 1e-5 {ex_:.3f}, 1e-5 -> A/2 {ex2:.3f}; poprawka samouzgodnienia A_res / A {corr:.1e}; A_L {AL:.2e} j.a. wobec A {2 * GA:.2e}")
pr('=== H1100t: czas ustalania z archiwow (GAM 5e-4: 1097; 2,5e-4: 1099), ostatnia chwila |L - L_konc| > 10 % maksimum ===')
def ts(d, f):
    ls = open(os.path.join(d, f + '.txt')).read().splitlines(); r = np.array([[float(x) for x in l.split()[:5]] for l in ls if l and l[0].isdigit()]); t, L = r[:, 1], r[:, 4]; e = abs(L - L[int(.8 * len(L)):].mean()); return t[np.where(e > .1 * e.max())[0][-1]]
H['t'] = True; xs = []
for ch in ('F0', 'F1'):
    for k in ('k05', 'k10'):
        a, b = ts(os.environ['R97'], f'H2_P_F_H_{ch}_n2_L2_q10_{k}'), ts(os.environ['R99'], f'G25_A_P_F_H_{ch}_n2_L2_q10_{k}'); H['t'] &= 1.5 <= b / a <= 2.5; xs += [a * 5e-4, b * 2.5e-4]; pr(f"  {ch} {k}: t_s {a:.0f} / {b:.0f} j.a.; GAM t_s {a * 5e-4:.2f} / {b * 2.5e-4:.2f}; stosunek {b / a:.2f}")
c = float(np.mean(xs)); pr(f"  srednio GAM t_s = {c:.2f} -> przy GAM = A/2: t_s = {c / GA * AT * 1e9:.1f} ns = {2 * c:.1f} czasow zycia 2P")
pr('=== H1100u: czy blokada przezyje pelne tlumienie czastki (N_max / N_RR) ===')
NX = lambda nn, g, W, k=1., kap=None: (.2 * k * g * g if kap is None else kap) * nn * math.exp(-(nn * W / nn ** 2) ** 2 / 2) / (2 * g * 2 * math.pi * nn ** 3)
kn = {(1, 10): 0, (2, 10): 0, (1, 30): 0, (2, 30): 1, (1, 137): 1, (2, 137): 1}; good = 0
for (nn, cc), hold in kn.items(): q = NX(nn, 1e-3, .25) / NR(nn, cc); good += (q > 1) == bool(hold); pr(f"  875: n {nn} c {cc}: {q:.3g} ({'trzyma' if hold else 'peka'})")
qa, qg = NX(2, GA, 2.) / NR(2, 137), NX(2, 2.5e-4, 2.) / NR(2, 137); H['b'] = good == 6; H['u'] = qa < 1; pr(f"  2P GAM 2,5e-4: {qg:.3g};  GAM = A/2: {qa:.3g};  najmniejsze GAM dla k 1: {GA / qa:.2e} j.a.")
w = lambda g: g / AT / math.pi / 1e6
pr(f"=== szerokosc linii GAM / pi (raport): A/2 {w(GA):.1f} MHz = {w(GA) * 4.135667696e-3:.4f} ueV; 2,5e-4 {w(2.5e-4):.3e} MHz; 5e-4 {w(5e-4):.3e} MHz; GAM = A/2 = {GA:.4e} j.a. (model 0,94 tau: {GM:.4e}) ===")
pr('=== prognoza 1096 / 1099 po odjeciu podlogi (raport), k 0,5 / 1 / -> 0 ===')
for g in (5e-4, 2.5e-4): pr(f"  GAM {g}: " + ' / '.join(f'{z:+.3f}' for z in dv[g]))
pr('=== WERDYKTY ===')
for k in 'fortbu': pr(f"H1100{k}: {'TAK' if H[k] else 'NIE'}")
