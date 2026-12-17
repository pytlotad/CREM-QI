# Audit 1105 POST HOC (after the rules): (1) when F = 0 and F = 1 part, (2) the fall of L in G3_F0, (3) other starts at GAM 1e-4 (posthoc.sh).  python3 -B post1105.py > out/post1105.txt
import os, numpy as np
D5 = os.path.dirname(os.path.abspath(__file__)); pr = lambda t: print(t, flush=True)
def cols(p):
    ls = open(os.path.join(D5, 'out', p + '.txt')).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    return {k: np.array(v) for k, v in zip(hd, zip(*[[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]))}, ls[-1].startswith('# END') and not any('STOP' in l for l in ls)
for g in ('G1', 'G3', 'G10', 'S'):
    a, b = cols(f'runs/{g}_F0')[0], cols(f'runs/{g}_F1')[0]; m = min(len(a['t']), len(b['t'])); d = np.abs(a['L'][:m] - b['L'][:m]); t = a['t'][:m]
    pr(f"{g}: |L(F0) - L(F1)| najwieksze do chwili t: " + ' '.join(f"{int(T)}: {d[t <= T].max():.1e}" for T in (1e3, 3e3, 1e4, 2e4, 4e4, 8e4, 1.2e5, 1.6e5, 2e5)))
c = cols('runs/G3_F0')[0]; t = c['t']; pr('G3_F0: t, J - 2, L, rmin, cos psi, <cos> w oknach 5 000')
for T in range(90000, 200000, 5000):
    w = (t >= T) & (t < T + 5000); pr(f"  {T} J - 2 {c['J_tot'][w].mean() - 2:+.1e} L {c['L'][w].mean():.4f} ({c['L'][w].min():.4f} - {c['L'][w].max():.4f}) rmin {c['rmin'][w].min():.4f} cos {c['Rread'][w].mean():.5f}")
P = os.path.join(D5, 'out', 'post')
for f in sorted(x[:-4] for x in (os.listdir(P) if os.path.isdir(P) else []) if x.endswith('.txt')):
    c, ok = cols('post/' + f); m = len(c['t'])
    if m > 50: w = slice(int(.8 * m), m); pr(f"{f}: L - 1 " + ' '.join(f"{c['L'][int(i * m / 8):int((i + 1) * m / 8)].mean() - 1:+.4f}" for i in range(8)) + f" | J - 2 {c['J_tot'][w].mean() - 2:+.1e} L - 1 {c['L'][w].mean() - 1:+.1e} | {'ok' if ok else 'STOP'}")
