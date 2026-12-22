# Audit 1257: (A) integrable phases between photons -> three-gap return times, non-geometric first hits; (B) the 787 photon -> photon map
# M' = g(M) + Omega (-ln(M/2pi)) mod 2pi is expanding / mixing.  python3 -B thm1257.py
import os, math, numpy as np
H0 = os.path.dirname(os.path.abspath(__file__)); OUT = []; rng = np.random.default_rng(1257); TP = 2 * math.pi
def P(t): OUT.append(t); print(t, flush=True)
def ks(x, cdf):
    x = np.sort(x); n = len(x); c = cdf(x); return float(max(np.max(np.arange(1, n + 1) / n - c), np.max(c - np.arange(n) / n)))
def ks_disc(k, p):   # first hit k = 0, 1, 2, ... vs geometric P(K <= k) = 1 - (1-p)^(k+1), sup over integers
    k = np.asarray(k); m = int(k.max()); e = np.bincount(k, minlength=m + 1).cumsum() / len(k); g = 1 - (1 - p) ** (np.arange(m + 1) + 1); return float(np.max(np.abs(e - g)))
NU = {'zloty': (math.sqrt(5) - 1) / 2, 'sqrt2': math.sqrt(2) - 1, 'e-2': math.e - 2}
t1 = t2 = True
for nm, nu in NU.items():
    for p in (.1, .01, .001):
        K = 200000; ph = np.mod(np.arange(K) * nu, 1.0); hit = np.nonzero(ph < p)[0]; gaps = np.unique(np.diff(hit)); t1 &= len(gaps) <= 3
        phi0 = rng.random(100000); kmax = int(10 / p) + 10; first = np.full(len(phi0), -1)
        for k in range(kmax):
            m = (first < 0) & (np.mod(phi0 + k * nu, 1.0) < p); first[m] = k
            if (first >= 0).all(): break
        d = ks_disc(first, p); t2 &= d >= .2
        P(f'obrot {nm} p {p}: rozne czasy powrotu {len(gaps)} {list(gaps[:3])}; pierwsze trafienie: srednia {first.mean():.1f} (geom. {(1 - p) / p:.1f}), max {first.max()} (1/p {1 / p:.0f}); KS wobec geom. {d:.3f}')
P(f'T1: {"TAK" if t1 else "NIE"}'); P(f'T2 (GLOWNA A): {"TAK" if t2 else "NIE"}')
for p in (.1, .03):
    nu1, nu2 = NU['zloty'], NU['sqrt2']; a, b = rng.random(100000), rng.random(100000); first = np.full(len(a), -1)
    for k in range(int(20 / p ** 2)):
        m = (first < 0) & (np.mod(a + k * nu1, 1.0) < p) & (np.mod(b + k * nu2, 1.0) < p); first[m] = k
        if (first >= 0).all(): break
    P(f'raport 2D p {p}: srednia {first[first >= 0].mean():.1f} (geom. {(1 - p * p) / p ** 2:.1f}), nietrafione {int((first < 0).sum())}, KS wobec geom.(p^2) {ks_disc(first[first >= 0], p * p):.3f}')
def run(Om, gk, N=1000000, burn=1000):
    M = rng.random() * TP; U = np.empty(N); th = np.empty(N); ly = 0.0
    for i in range(N + burn):
        u = M / TP; t = -math.log(u); gp = 1 + gk * math.cos(M); dd = abs(gp - Om / M)
        if i >= burn: U[i - burn] = u; th[i - burn] = t; ly += math.log(dd)
        M = math.fmod(M + gk * math.sin(M) + Om * t, TP)
        if M <= 0: M += TP
    from scipy.stats import spearmanr
    return ks(U, lambda x: x), float(spearmanr(U[:-1], U[1:])[0]), ks(th, lambda x: 1 - np.exp(-x)), ly / N
try:
    import scipy  # noqa
except ImportError:
    scipy = None
t3 = True
for Om in (100., 1e3, 1e4, 8.3e6, 10.4):
    for gk in (.3, 0.):
        if scipy is None: raise SystemExit('brak scipy')
        du, rs, dt, ly = run(Om, gk); ok = du <= .005 and abs(rs) <= .005 and dt <= .005 and ly > 0
        rep = Om == 10.4 or gk == 0.
        if not rep: t3 &= ok
        P(f'mapa Omega {Om:g} g {"M + 0,3 sin M" if gk else "identycznosc"}: KS U {du:.4f}, Spearman {rs:+.4f}, KS theta/Exp {dt:.4f}, Lapunow {ly:.3f}{" (raport)" if rep else (" TAK" if ok else " NIE")}')
P(f'T3 (GLOWNA B): {"TAK" if t3 else "NIE"}')
P('kanaly: E1 bez spinu -- jednakowo wodor F = 0 / F = 1 i p-Ps / o-Ps')
open(os.path.join(H0, 'out', 'thm1257.txt'), 'w').write('\n'.join(OUT) + '\n')
