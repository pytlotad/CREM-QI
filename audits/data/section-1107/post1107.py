# Audit 1107 POST HOC (after the rules): residual of L in the last parts of the runs, its line equivalent (slope of 1104: -21 600 MHz per unit L), settled point at the U0 of the runs, short trials against Q.
# F=<compiled force1107.cpp> [TR=<dir with trials t_b*.txt>] python3 -B post1107.py > out/post1107.txt
import os
D = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(D, 'ana1107.py')).read(); __file__ = os.path.join(D, 'ana1107.py')
exec(src[:src.index('X = {}')]); exec(src[src.index('# (2) runs'):src.index("pr('L - 1 w")])
SL = -21600.
pr('A. L - 1 w dwudziestych czesciach drugiej polowy biegu (x 1e-5); blad sredniej z 5 blokow ostatniej 1/5')
for k, (c, ok) in R.items():
    m = len(c['t']); v = [c['L'][int(i * m / 20):int((i + 1) * m / 20)].mean() - 1 for i in range(10, 20)]
    w = c['L'][int(.8 * m):] - 1; b = np.array([x.mean() for x in np.array_split(w, 5)]); e = b.std(ddof=1) / 5 ** .5
    pr(f"  {k}: " + ' '.join(f'{x * 1e5:+.1f}' for x in v) + f" | srednia {w.mean() * 1e5:+.2f} +- {e * 1e5:.2f} -> linia {SL * w.mean():+.2f} +- {abs(SL) * e:.2f} MHz")
pr('B. punkt ustalony modelu przy U0 biegow, BETA 8e-4')
os.environ['BETA'] = '0.0008'
for U in (2e-7, 2e-6, 1e-5 / 3, 1e-5):
    L = 1.
    for g in (1e-5, 1e-6, 1e-7, GA): r = lk(U, g, .25, L); L = 1 + r['L']
    pr(f"  U0 {U:.2e}: {'blokada' if r['ok'] else 'BRAK'} L - 1 {r['L']:+.2e} J - 2 {r['J']:+.1e}")
T = os.environ.get('TR')
if T:
    pr('C. proby TEND 50 000 (U0 1e-5, F0, J 2,02) i Q_F0 w tych samych oknach po 5 000: L - 1')
    def rd(p):
        ls = open(p).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); return a[:, hd.index('t')], a[:, hd.index('L')]
    for n, p in [('Q 8e-4', os.path.join(RUNS, 'Q_F0.txt'))] + [(b, os.path.join(T, f't_b{b}.txt')) for b in ('0.001', '0.005', '0.05')]:
        t, l = rd(p); pr(f"  {n}: " + ' '.join(f"{l[(t >= k * 5e3) & (t < (k + 1) * 5e3)].mean() - 1:+.4f}" for k in range(10)))
