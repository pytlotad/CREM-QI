# prediction for 1345 (theory, before prereg): runmap of ../section-1344/map1344.py copied verbatim (O(N) recursion, radial overlap neglected),
# initial field = Nold coherent passes of J = 1.  Scan small Nold and the initial relative phase D0; capture time t U0 from start 0.95 or nan.
import math, sys, numpy as np
def runmap(mu, U0, Nold, D0, J0=0.95, tmax_u=0.06):
    W = 0.5 / mu; J, t, k = J0, 0.0, 0; S = Nold * math.exp(-(W * mu) ** 2 / 2) * complex(math.cos(D0), math.sin(D0)); Jmin = Jmax = J
    while t * U0 < tmax_u:
        T = 2 * math.pi * J ** 3 / mu; D = math.atan2(S.imag, S.real) if abs(S) > 0 else 0.0
        if k == 0 and Nold == 0: D = 0.0   # empty field: no guidance in the first pass
        w = math.exp(-(J * W / (J * J / mu)) ** 2 / 2); Jn = J + U0 * T * J * math.sin(D)
        S = S * complex(math.cos(-2 * math.pi * Jn), math.sin(-2 * math.pi * Jn)) + w * complex(math.cos(-2 * math.pi * Jn), math.sin(-2 * math.pi * Jn))
        t += T; J = Jn; k += 1; Jmin = min(Jmin, J); Jmax = max(Jmax, J)
        if abs(J - 1) < .005: return t * U0, J, Jmin, Jmax
    return float('nan'), J, Jmin, Jmax
if __name__ == "__main__" and sys.argv[1:2] != ["table"]:
    Ns = [int(x) for x in sys.argv[1].split(',')] if len(sys.argv) > 1 else [0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 30]
    U0s = {'H': (2e-7, 1e-6), 'Ps': (4e-6,)}
    for name, mu in (('H', 1 / (1 + 1 / 1836.15267343)), ('Ps', 0.5)):
        for U0 in U0s[name]:
            for N in Ns:
                res = [runmap(mu, U0, N, d0, tmax_u=0.3) for d0 in np.arange(0, 2 * math.pi, math.pi / 4)]
                print(name, f'U0 {U0:g} Nold {N:3d}', ' '.join(f'{x[0]:.4f}' if x[0] == x[0] else f'nan({x[1]:.3f})' for x in res), flush=True)
# 1345 prediction table: python3 -B map1345.py table -> out/map1345.txt (32 start phases D0, N 5 / 10 / 20; H at U0 1e-6, Ps at 4e-6)
def table():
    MU = {'H': 1 / (1 + 1 / 1836.15267343), 'Ps': 0.5}; U = {'H': 1e-6, 'Ps': 4e-6}; out = {}
    for name in ('H', 'Ps'):
        for N in (5, 10, 20):
            out[(name, N)] = [runmap(MU[name], U[name], N, d0, tmax_u=0.4)[0] for d0 in np.arange(32) * 2 * math.pi / 32]
    return out
if __name__ == '__main__' and sys.argv[1:2] == ['table']:
    import os; os.makedirs('out', exist_ok=True); L = []; T = table()
    for (name, N), v in T.items():
        v = np.array(v); L.append(f'{name} N {N:2d} tU min {np.nanmin(v):.4f} max {np.nanmax(v):.4f} mean {np.nanmean(v):.4f} nan {int(np.isnan(v).sum())}  ' + ' '.join(f'{x:.4f}' for x in v))
    for name in ('H', 'Ps'):
        s = (np.array(T[(name, 20)]) - np.array(T[(name, 10)])) / 10; s2 = (np.array(T[(name, 10)]) - np.array(T[(name, 5)])) / 5
        L.append(f'{name} slope (t20 - t10) / 10: min {s.min():.5f} max {s.max():.5f}; (t10 - t5) / 5: min {s2.min():.5f} max {s2.max():.5f}')
    open('out/map1345.txt', 'w').write('\n'.join(L) + '\n'); print('\n'.join(L))
