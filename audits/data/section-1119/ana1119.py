# Audit 1119: rules H1119h, l, k, t, e (prereg1119.txt).  RUNS=<out/runs> A11=<unpacked runs of 1111> python3 -B ana1119.py [SC = time scale for dry runs]
# x = L - Lcm - 1 (relative L); windows of 1e4 (sin^4 weights); D (1097/1112 reading) in 2e4 - 5e4 vs 1111 N; chi lag = mean sin(thch) for t > 1e4;
# torques per unit time: psi Np, chi Nch, radiation NL (FEM columns, cycle integrals / cycle time).
import os, math, numpy as np
D0 = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ['RUNS']; A11 = os.environ['A11']; SC = float(os.environ.get('SC', 1))
p = os.path.join(D0, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
RUNS = os.environ['RUNS']; H = {}; pr = lambda t: print(t, flush=True); NDEF = 1.459e-7; UC = 4.57e-6; R = {}; ok = True
for ch in ('F0', 'F1'):
    n = rd(os.path.join(A11, 'N_' + ch + '.txt'), 1., 1); dn = av(n, 'D', 2e4, 5e4)
    for tag, f in (('C050', .5), ('C100', 1.), ('C200', 2.)):
        path = os.path.join(RUNS, f'{tag}_{ch}.txt'); c = cols(path); ok &= c['ok']; r = rd(path, 1., 1); r['t'] = r['t'] / SC; t = c['t'] / SC; T = np.diff(c['t']).mean()
        X = [av(r, 'x', a, a + 1e4) for a in range(0, 50000, 10000)]; dD = av(r, 'D', 2e4, 5e4) - dn; u = t > 1e4
        sl = float(np.mean(np.sin(c['thch'][u]))); tq = [float(c[k][u].mean() / T) for k in ('Np', 'Nch', 'NL')]
        R[tag, ch] = dict(X=X, dD=dD, sl=sl, s=1 / f)
        pr(f"{tag} {ch} (U0_chi = {f} U*_chi = {f * UC:.3e} Ha): x w oknach 1e4: " + ' '.join(f"{v:+.2e}" for v in X) + f"; D - D(N) (2-5e4) {dD:+.3f} MHz; <sin thch> {sl:+.3f} (U*_chi/U0_chi {1 / f:.2f});"
           + f" momenty / czas psi {tq[0]:+.3e} chi {tq[1]:+.3e} promien. {tq[2]:+.3e} suma {sum(tq):+.2e}")
C = ('F0', 'F1')
H['h'] = ok
H['l'] = all(abs(R['C200', c]['X'][4]) <= 5e-4 and abs(R['C200', c]['X'][4] - R['C200', c]['X'][2]) <= 3e-4 for c in C)
H['k'] = all(R['C050', c]['X'][4] - R['C050', c]['X'][1] >= 1e-3 for c in C)
H['t'] = all(abs(abs(R['C200', c]['sl']) - .5) <= .2 for c in C)
H['e'] = all(abs(R['C200', c]['dD']) <= 10 for c in C)
for q in 'hlkte': pr(f"H1119{q}: {'TAK' if H[q] else 'NIE'}")
