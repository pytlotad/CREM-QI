# Audit 1397: fast part of the classical polarizability of the 1S torus (C = 1e7, no Sommerfeld precession; p1397 runs).
import os, math
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(H, 'out', 'ana1397.txt'); T1, TEND = 1e5, 4.4e5
E = math.sqrt(0.75)
def pred(Fh, L0):   # classical limit of second-order Stark, n = 1: (17 - 3 (A.F)^2 - 9 (L.F)^2) / 8; A along x (|A| = e), L along z
    e = math.sqrt(max(0.0, 1 - L0 * L0)); return (17 - 3 * (e * Fh[0]) ** 2 - 9 * (L0 * Fh[2]) ** 2) / 8
RUNS = {'B0': (0.5, 0, 90, 0), 'X1': (0.5, 1e-4, 90, 0), 'X2': (0.5, 2e-4, 90, 0), 'X4': (0.5, 4e-4, 90, 0),
        'Y1': (0.5, 1e-4, 90, 90), 'Y2': (0.5, 2e-4, 90, 90), 'Y4': (0.5, 4e-4, 90, 90),
        'Z1': (0.5, 1e-4, 0, 0), 'Z2': (0.5, 2e-4, 0, 0), 'Z4': (0.5, 4e-4, 0, 0),
        'CB0': (1.0, 0, 90, 0), 'CY2': (1.0, 2e-4, 90, 90), 'CZ2': (1.0, 2e-4, 0, 0)}
P = []; p = P.append; mean = {}; al = {}
def load(name, F):
    a = np.loadtxt(os.path.join(H, 'out', 'runs', name + '.txt'), comments='#'); t, r = a[:, 1], a[:, 2:5]
    dt = np.diff(np.concatenate([[0.0], t]))
    if F: PS = 2 * math.pi / (1.5 * F); N = int(math.floor((TEND - T1) / PS)); te = T1 + N * PS
    else: N, te = 0, TEND
    s = (t > T1) & (t <= te); return (r[s] * dt[s][:, None]).sum(0) / dt[s].sum(), N, t[s][0], t[s][-1]
for name, (L0, F, th, ph) in RUNS.items():
    if F: continue
    m, N, ta, tb = load(name, 0); mean[L0] = m
    ref = np.array([-1.5 * math.sqrt(1 - L0 * L0), 0, 0])
    p(f'{name}: L0 {L0}: <r> ({m[0]:+.9f}, {m[1]:+.3e}, {m[2]:+.3e}); odchylenie od -(3/2) e x^: {np.linalg.norm(m - ref):.3e} (t {ta:.0f} .. {tb:.0f})')
K = all(np.linalg.norm(mean[L0] - np.array([-1.5 * math.sqrt(1 - L0 * L0), 0, 0])) <= 2e-5 for L0 in mean)
for name, (L0, F, th, ph) in RUNS.items():
    if not F: continue
    Fh = np.array([math.sin(math.radians(th)) * math.cos(math.radians(ph)), math.sin(math.radians(th)) * math.sin(math.radians(ph)), math.cos(math.radians(th))])
    m, N, ta, tb = load(name, F); al[name] = -((m - mean[L0]) @ Fh) / F; pr = pred(Fh, L0)
    p(f'{name}: L0 {L0} F {F:.0e} F^ ({Fh[0]:+.0f},{Fh[1]:+.0f},{Fh[2]:+.0f}): N {N} okresow Starka; <r> ({m[0]:+.6e}, {m[1]:+.6e}, {m[2]:+.6e}); '
      f'alpha {al[name]:+.5f} j.a.; przewidywanie {pr:.5f}; stosunek {al[name] / pr:.4f}')
R1 = all(abs(al[k] / pred(np.array([math.sin(math.radians(RUNS[k][2])) * math.cos(math.radians(RUNS[k][3])), math.sin(math.radians(RUNS[k][2])) * math.sin(math.radians(RUNS[k][3])), math.cos(math.radians(RUNS[k][2]))]), RUNS[k][0]) - 1) <= 0.03 for k in ('X2', 'Y2', 'Z2', 'CY2', 'CZ2'))
R2 = True
for o in 'XYZ':
    v = [al[o + s] for s in '124']; sp = (max(v) - min(v)) / abs(np.mean(v)); R2 = R2 and sp <= 0.03
    p(f'liniowosc {o}: {v[0]:.5f} {v[1]:.5f} {v[2]:.5f} rozrzut {sp * 100:.2f} %')
av = (al['X2'] + al['Y2'] + al['Z2']) / 3; avc = (2 * al['CY2'] + al['CZ2']) / 3
p(f'srednia po orientacjach L = 1/2: {av:.5f} j.a. (przewidywanie 1,9375); okrag L = 1: {avc:.5f} (1,75)')
p(f'wobec pomiaru 4,503(49): L = 1/2 {av / 4.503:.4f} x, z {(av - 4.503) / 0.049:+.1f}; okrag {avc / 4.503:.4f} x; wobec 4,0(1,3): z {(av - 4.0) / 1.3:+.2f}')
R3 = abs(av / 4.503 - 1) <= 0.10
p(f'K (kontrola): {"TAK" if K else "NIE"}'); p(f'R1: {"TAK" if R1 else "NIE"}'); p(f'R2: {"TAK" if R2 else "NIE"}'); p(f'R3 (GLOWNA): {"TAK" if R3 else "NIE"}')
open(OUT, 'w').write('\n'.join(P) + '\n'); print('\n'.join(P))
