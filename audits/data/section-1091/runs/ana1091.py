# Audit 1091: rules H1091g, n, k, m (prereg1091.txt).  env SCR.
import os, tarfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..'); S = os.environ['SCR']; OUT = open(os.path.join(D, '..', 'out', 'ana1091.txt'), 'w')
def pr(s): print(s); OUT.write(s + '\n')
def load(sec, r):
    d = os.path.join(S, f'a{sec}'); os.makedirs(d, exist_ok=True)
    if not os.path.isdir(d + '/runs'): tarfile.open(os.path.join(A, f'section-{sec}', 'runs', f'runs{sec}.tar.xz')).extractall(d, filter='data')
    T = open(f'{d}/runs/{r}.txt').read().splitlines(); c = [l for l in T if l.startswith('# k t ')][0][2:].split()
    d = np.array([l.split() for l in T if l and l[0] != '#'], float); return {k: d[:, i] for i, k in enumerate(c)}
PS = 0.006 * 1.01 ** np.arange(int(np.log(.08 / .006) / np.log(1.01)) + 1)
def fit(u, x, P):
    M = np.stack([np.cos(2 * np.pi * u / P), np.sin(2 * np.pi * u / P), np.ones_like(u)], 1); return 1 - np.var(x - M @ np.linalg.lstsq(M, x, rcond=None)[0]) / np.var(x)
def one(sec, r):
    c = load(sec, r); om = np.cumsum(c['dtheta-2pi']); s = slice(600, None); u, L = om[s], c['L'][s]; x = L - np.polyval(np.polyfit(u, L, 2), u)
    R = np.array([fit(u, x, p) for p in PS]); i = R.argmax(); far = np.abs(np.log(PS / PS[i])) > .2; j = np.where(far, R, -1).argmax(); N = len(om)
    rate = (u[-1] - u[0]) / (len(u) - 1); o = dict(P=PS[i], R2=R[i], P2=PS[j], R22=R[j], A=x.std(), x=x, u=u, cyc=PS[i] / rate, Lm=c['L'][int(.8 * N):].mean(), Lh=c['L'][N // 2:].mean(), c=c)
    pr(f"  {r:34s} P {o['P']:.4f} rad ({o['cyc']:.0f} cykli) R2 {o['R2']:.2f} | drugi {o['P2']:.4f} R2 {o['R22']:.2f} | A {o['A']:.2e} p-p {np.ptp(x):.2e} | L 20% {o['Lm']:.7f} L 50% {o['Lh']:.7f} | om {om[-1]:.4f}"); return o
K = ('k05', 'k10', 'k20'); pr('=== 1073 (DX 0,4) ==='); a = [one(1073, f'Z_P_Q_H_Z_n3_L3_q10_{k}') for k in K]; pr('=== 1075 (DX 0,2) ==='); b = [one(1075, f'Z_P_Q_H_Z_n3_L3_q10_{k}_dx02') for k in K]
pr('=== pary ==='); g = n = m = 0
for k, p, q in zip(K, a, b):
    N = min(len(p['x']), len(q['x'])); rho = np.corrcoef(p['x'][:N], q['x'][:N])[0, 1]; ra = q['A'] / p['A']; dm = q['Lm'] - p['Lm']
    G = abs(p['P'] / .0238 - 1) <= .15 and abs(q['P'] / .0119 - 1) <= .15 and ra <= .5; Q = rho >= .8 and .8 <= ra <= 1.25; g += G; n += Q; m += abs(dm) <= 5e-5
    pr(f"  {k}: P {p['P']:.4f} -> {q['P']:.4f} | A(0,2)/A(0,4) {ra:.3f} | rho {rho:+.3f} | dL srednia {dm:+.2e} | g {'T' if G else 'N'} n {'T' if Q else 'N'}")
sp = lambda v: (max(v) - min(v)) / np.mean(v); r1, r2 = sp([p['P'] for p in a]), sp([p['cyc'] for p in a]); pr(f"  rozrzut okresu DX 0,4: w kacie {r1:.3f}, w cyklach {r2:.3f}")
pr('=== RAPORT 1087 3D3/2 F0 ==='); e = [one(1087, f'H3_P_F_H_F0_n3_L4_q10_{k}') for k in K]; kk = [.5, 1, 2]
pr(f"  L - 2 (k -> 0, liniowo): ostatnie 20 % {np.polyfit(kk, [o['Lm'] - 2 for o in e], 1)[1]:+.3e}, druga polowa {np.polyfit(kk, [o['Lh'] - 2 for o in e], 1)[1]:+.3e}; wplyw na wklad 3D3/2 ok. {-.9623 / 5.936e-4 * (np.polyfit(kk, [o['Lh'] - o['Lm'] for o in e], 1)[1]):+.3f} MHz")
pr('=== WERDYKTY ===')
for k, v in (('g (GLOWNA G)', g >= 2), ('n', n == 3), ('k', r1 < r2), ('m', m == 3)): pr(f"H1091{k}: {'TAK' if v else 'NIE'}")
OUT.close()
