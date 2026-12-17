# Audit 1110: rules H1110h, p, m, f (prereg1110.txt).  python3 -B ana1110.py [env RUNS, SC = time scale for dry runs].
# x = L - Lcm - 1; mean of x: Hann weight sin^2 over the blind half; model point: out of ../section-1109/out/cand1109.txt (BETA 0, U0 2e-6).
import os, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ.get('RUNS', os.path.join(D, 'out', 'runs')); SC = float(os.environ.get('SC', 1)); H = {}; pr = lambda s: print(s, flush=True); XM = -7.83e-7
def rd(p):
    ls = open(p).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()])
    return {h: a[:, i] for i, h in enumerate(hd)}, ls[-1].startswith('# END') and not any('STOP' in l or '# 1107 BETA' in l for l in ls)
R = {f'{a}_{c}': rd(os.path.join(RUNS, f'{a}_{c}.txt')) for a in 'ZY' for c in ('F0', 'F1')}; H['h'] = all(v[1] for v in R.values()); P = []; M = {}
for k, (c, ok) in R.items():
    t = c['t'] / SC; x = c['L'] - c['Lcm'] - 1; sd = lambda a, y=c['J_tot']: y[(t >= a) & (t < a + 5e4)].std(); r0 = sd(45e4)
    pr(f"{k}: {'ok' if ok else 'STOP'}; rozrzut J (x 1e-6) w oknach po 50 tys.: " + ' '.join(f'{1e6 * sd(a):.1f}' for a in np.arange(0, 99e4, 5e4)))
    for a in (60e4, 70e4, 80e4, 90e4, 95e4):
        q, w = sd(a) / r0, (475e3 / (a + 25e3)) ** .5; P.append(abs(q / w - 1)); pr(f"   okno {a / 1e3:.0f} tys. / okno 450 tys.: bieg {q:.4f} wzor {w:.4f} stosunek {q / w:.3f}")
    u = (t >= 5e5) & (t <= 1e6); h = np.sin(np.pi * (t[u] - 5e5) / 5e5) ** 2; M[k] = float((h * x[u]).sum() / h.sum())
    pr(f"   srednie x (500 - 1000 tys., Hann) {M[k]:+.3e}, zwykla srednia {x[u].mean():+.2e}; minus punkt modelu ({XM:+.2e}) = {M[k] - XM:+.2e} = {-21600 * (M[k] - XM):+.4f} MHz = {-21600 * (M[k] - XM) * 4.135667696e-3:+.1e} ueV; srednie J - 2 {(h * (c['J_tot'][u] - 2)).sum() / h.sum():+.1e}")
H['p'] = max(P) <= .05; H['m'] = all(abs(v - XM) <= 7e-7 for v in M.values()); H['f'] = all(abs(M[f'{a}_F0'] - M[f'{a}_F1']) <= 2e-7 for a in 'ZY'); pr(f'najwieksze odchylenie od wzoru {max(P):.3f}')
for q in 'hpmf': pr(f"H1110{q}: {'TAK' if H[q] else 'NIE'}")
