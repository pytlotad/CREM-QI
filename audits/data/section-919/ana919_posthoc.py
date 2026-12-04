# Audit 919 POST HOC (after results; not rules): psi / chi torque cancellation, torque per field phase (stiffness), identity J - n = x_psi - L p,
# and the 1S energy shift the lock position (J, L) carries: R_ref(J, L) - R_ref(n, 1/2) [ueV], split into the J part and the L part.
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(D, 'ana919.py')).read().split("# --- H919b")[0]; exec(src)
def Rref(mu, M, C, J, L):
    al = 1 / C; N = J - L + math.sqrt(L * L - al * al); a = J * J / mu
    return mu * C * C * ((1 + al * al / (N * N)) ** -0.5 - 1) + mu / (2 * J * J) - 1 / (8 * M * C * C * a * a)
HA_EV = 27.211386245988; UE = lambda x: x * HA_EV * 1e6
for nm in sorted(p[:-4] for p in os.listdir(O) if p.endswith('.txt')):
    t = nm.split('_'); sp, ch, n, q = t[2], t[3], int(t[4][1:]), int(t[6][1:])
    h, c, _ = parse(open(os.path.join(O, nm + '.txt'))); r = clocks(h, c, n); i0 = int(0.8 * len(c['t']))
    m = {x: c[x][i0:].mean() for x in ('thps', 'thch', 'Nps', 'Nch')}
    M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; C = h['C']; J, L = n + r['J'], 0.5 + r['L']
    ident = r['xps'] - L * r['p'] - (r['J'] if sp == 'H' and ch == 'Z' else np.nan)
    dJL, dJ, dL = (UE(Rref(mu, M, C, a, b) - Rref(mu, M, C, n, 0.5)) for a, b in ((J, L), (J, 0.5), (n, L)))
    print(f"{sp} {ch:3s} n{n} q{q:3d}: Nps/Nch {m['Nps'] / m['Nch']:+.4f} | Nps/thps {m['Nps'] / m['thps']:+.3e} Nch/thch {m['Nch'] / m['thch']:+.3e} | thch/thps {m['thch'] / m['thps']:+.3f}"
          f" | xps - L p - (J - n) [Z] {ident:+.1e} | (n - L) p {(n - L) * r['p']:+.2e} vs J - n {r['J']:+.2e} | R_ref(J,L) - R_ref(n,1/2) {dJL:+.3f} ueV (J {dJ:+.3f}, L {dL:+.3f})")
