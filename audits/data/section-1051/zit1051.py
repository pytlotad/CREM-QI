#!/usr/bin/env python3
# Audit 1051: is the flux c of the annihilation rule (1050) the relative speed of two charges in the model's Dirac oscillation
# (713/718: amplitude hbar/2mc per axis, frequency 2mc^2/hbar -> velocity amplitude c per axis)?  Monte Carlo (10^7 draws per
# variant, seed 1051) with analytic values where they exist.  Units c = 1.  Rule: prereg1051.txt.
import os, math
import numpy as np
D = os.path.dirname(os.path.abspath(__file__))
N = 10_000_000; rng = np.random.default_rng(1051)
out = []; P = out.append
def mean_se(x): return x.mean(), x.std(ddof=1) / math.sqrt(x.size)
P('Audyt 1051 -- strumien c z drgania Diraca? (N = %d na wariant, ziarno 1051, c = 1)' % N)
# (D) model object 718, independent phases: v_i = sin(phase_i) per axis (amplitude c)
ph1 = rng.uniform(0, 2 * np.pi, (N, 3)); ph2 = rng.uniform(0, 2 * np.pi, (N, 3))
v1 = np.sin(ph1); v2 = np.sin(ph2); dv = v1 - v2
nhat = rng.normal(size=(N, 3)); nhat /= np.linalg.norm(nhat, axis=1)[:, None]      # line of centres, isotropic
Dfull = mean_se(np.linalg.norm(dv, axis=1)); Dn = mean_se(np.abs((dv * nhat).sum(1))); Dz = mean_se(np.abs(dv[:, 2]))
Dsq = (dv**2).sum(1).mean()
P('(D) obiekt 718, fazy niezalezne: <|v1-v2|> %.5f(%.5f); <|dv_n|> (n izotropowe) %.5f(%.5f); <|dv_z|> %.5f(%.5f) [analit. 8/pi^2 = %.5f];'
  ' <|dv|^2> %.4f [3]' % (*Dfull, *Dn, *Dz, 8 / np.pi**2, Dsq))
P('    pojedyncza czastka <|v|> %.5f, <|v|^2> %.4f [3/2]' % (np.linalg.norm(v1, axis=1).mean(), (v1**2).sum(1).mean()))
# (Dc) correlated: second particle phase + pi on every axis -> v2 = -v1
dvc = 2 * v1
Dcf = mean_se(np.linalg.norm(dvc, axis=1)); Dcz = mean_se(np.abs(dvc[:, 2]))
P('(Dc) obiekt 718, fazy przeciwne: <|v1-v2|> %.5f(%.5f); <|dv_z|> %.5f(%.5f) [analit. 4/pi = %.5f]' % (*Dcf, *Dcz, 4 / np.pi))
# (A) Dirac eigenvalues of one velocity component: +-c, independent particles
s1 = rng.choice([-1.0, 1.0], N); s2 = rng.choice([-1.0, 1.0], N)
An = mean_se(np.abs(s1 - s2))
P('(A) wartosci wlasne skladowej +-c, niezalezne: <|dv_n|> %.5f(%.5f) [analit. 1]' % An)
# (B) isotropic directions, speed c
u1 = rng.normal(size=(N, 3)); u1 /= np.linalg.norm(u1, axis=1)[:, None]
u2 = rng.normal(size=(N, 3)); u2 /= np.linalg.norm(u2, axis=1)[:, None]
Bf = mean_se(np.linalg.norm(u1 - u2, axis=1))
P('(B) kierunki izotropowe, predkosc c: <|v1-v2|> %.5f(%.5f) [analit. 4/3 = %.5f]' % (*Bf, 4 / 3))
# (C) Beck circle, coplanar, independent phases
a = rng.uniform(0, 2 * np.pi, N); b = rng.uniform(0, 2 * np.pi, N)
Cf = mean_se(np.hypot(np.cos(a) - np.cos(b), np.sin(a) - np.sin(b)))
P('(C) okrag Becka, wspolplaszczyznowe: <|v1-v2|> %.5f(%.5f) [analit. 4/pi = %.5f]' % (*Cf, 4 / np.pi))
chk = [(Dz[0], 8 / np.pi**2), (An[0], 1.0), (Bf[0], 4 / 3), (Cf[0], 4 / np.pi), (Dcz[0], 4 / np.pi)]
k = all(abs(m / t - 1) < 1e-3 for m, t in chk)
P('H1051k (MC = analityka do 1e-3): %s (max wzgl. %.1e)' % ('TAK' if k else 'NIE', max(abs(m / t - 1) for m, t in chk)))
P('H1051g (obiekt 718, <|v1-v2|> = c do 1e-3): %s (%.5f)' % ('TAK' if abs(Dfull[0] - 1) < 1e-3 else 'NIE', Dfull[0]))
P('H1051n (obiekt 718, <|dv_n|> = c do 1e-3): %s (%.5f)' % ('TAK' if abs(Dn[0] - 1) < 1e-3 else 'NIE', Dn[0]))
P('H1051q (wartosci wlasne Diraca, <|dv_n|> = c do 1e-3): %s (%.5f)' % ('TAK' if abs(An[0] - 1) < 1e-3 else 'NIE', An[0]))
txt = '\n'.join(out) + '\n'; open(os.path.join(D, 'out', 'zit1051.txt'), 'w').write(txt); print(txt)
