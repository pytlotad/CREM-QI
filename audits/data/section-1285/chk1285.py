# Audit 1285: Compton-wave echo off the partner as prototype guidance -- magnitude vs U*, orbit average as a function of J -> out/chk1285.txt
import os, math
import numpy as np
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
al = 7.2973525643e-3; mp = 1836.15267343; Ha = 27.211386245988   # eV
hbar = 6.582119569e-16; mc2 = 510998.95   # eV s, eV
wC = mc2 / hbar; tau = 1 / (al * wC)
P(f'R0: omega_C {wC:.4e} 1/s; pole wychodzace o amplitudzie kulombowskiej traci m c^2 w 1/(alfa omega_C) = {tau:.3e} s -> A = 1 tylko jako gorna granica pola stojacego')
cases = {'He (H, fala e- od p)': (mp / (1 + mp), al**2 / mp, al), 'Hp (H, fala p od e-)': (mp / (1 + mp), al**2, al / mp), 'Ps (fala e- od e+)': (0.5, al**2, al)}
def Ustar(mu, n, L, e): return (2 / 3) * al**3 * mu * (1 + e * e / 2) / (n * L**5)
def depth(mu, rj, lb, a, e, N=None):
    # |< rj / r^2 exp(2 i r / lb) >| over mean anomaly; resolve phase: steps per radian of 2r/lb >= 20
    span = 2 * a * max(e, 1e-12) * 2 / lb
    N = N or int(max(2e5, 40 * span))
    M = (np.arange(N) + 0.5) * 2 * np.pi / N; E = M.copy()
    for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    r = a * (1 - e * np.cos(E))
    return abs(np.mean(rj / r**2 * np.exp(2j * r / lb))), N
ok1 = True; P('R1: glebokosc grzebienia D (A = 1) wobec U* (Ha; eV w nawiasie); okno toru 1116 [1e-8; 1e-6] Ha')
pred = {'He (H, fala e- od p)': '<', 'Hp (H, fala p od e-)': '>', 'Ps (fala e- od e+)': '>'}
for name, (mu, rj, lb) in cases.items():
    for n in (1, 2, 3, 4):
        a = n * n / mu; d = rj / a**2; us = Ustar(mu, n, n, 0.0)
        P(f'  {name} kolowa n {n}: D {d:.3e} ({d*Ha:.3e} eV)  U* {us:.3e}  D/U* {d/us:.3e}')
        if n == 2: ok1 &= (d < us) if pred[name] == '<' else (d > us)
    a = 4 / mu; e = math.sqrt(1 - 1 / 4); dc = rj / a**2
    if name.startswith('Hp'):   # phase span ~ 1e7 rad: stationary-phase estimate instead of brute force
        rp, ra = a * (1 - e), a * (1 + e)
        # turning points: r ~ r0 + r'' t^2/2, |contribution| = (rj/r0^2) * sqrt(pi lb / |r''|) / T per point, r'' = mu^-1 * 1/r0^2 (|F|/mu)
        T = 2 * math.pi * math.sqrt(mu * a**3)
        dd = sum(rj / r0**2 * math.sqrt(math.pi * lb / (1 / (mu * r0**2))) / T for r0 in (rp, ra)); how = 'faza stacjonarna'
    else:
        dd, Nn = depth(mu, rj, lb, a, e); how = f'numerycznie, N {Nn}'
    us = Ustar(mu, 2, 1, e); P(f'  {name} 2P (n 2, L 1, e 0,866): D {dd:.3e} ({how})  D/D_kol {dd/dc:.3e}  U* {us:.3e}  D/U* {dd/us:.3e}')
    ok1 &= (1e-4 <= dd / dc <= 1e-1)
P(f'R1 -> {"TAK" if ok1 else "NIE"}')
ok2 = True; P('R2: minima <U>(J) = (r_j/a^2) cos(2a/lb + delta), a = J^2/mu, na jednostke J przy J = n')
for name, (mu, rj, lb) in cases.items():
    for n in (1, 2, 3, 4):
        Nf = 2 * n / (math.pi * lb * mu)
        if Nf < 5e4:
            J = np.linspace(n - 0.5, n + 0.5, int(200 * Nf) + 1001); res = []
            for delta in (0.0, math.pi / 2, math.pi, 1.5 * math.pi):
                a = J**2 / mu; U = 1 / a**2 * np.cos(2 * a / lb + delta)
                res.append(int(np.sum((U[1:-1] < U[:-2]) & (U[1:-1] < U[2:]))))
            num = f'siatka (delta 0, pi/2, pi, 3pi/2): {res}'; ok2 &= all(abs(x - Nf) / Nf < 0.02 for x in res)
        else: num = 'siatka pominieta (N > 5e4)'
        ok2 &= Nf >= 10
        P(f'  {name} n {n}: N = 2J/(pi lb mu) {Nf:.4g}; {num}; odstep w a pi lb = {math.pi*lb*52917.721:.4g} fm')
P(f'R2 -> {"TAK" if ok2 else "NIE"}')
open(os.path.join(D, 'out', 'chk1285.txt'), 'w').write('\n'.join(OUT) + '\n')
