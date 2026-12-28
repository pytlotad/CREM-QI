# Audit 1398: fast part of the classical polarizability of the 1S torus, KS regularized (p1398 runs).
import os, math
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(H, 'out', 'ana1398.txt')
RUNS = {'B0': (0.5, 0, 90, 0), 'X1': (0.5, 1e-4, 90, 0), 'X2': (0.5, 2e-4, 90, 0), 'X4': (0.5, 4e-4, 90, 0),
        'Y1': (0.5, 1e-4, 90, 90), 'Y2': (0.5, 2e-4, 90, 90), 'Y4': (0.5, 4e-4, 90, 90),
        'Z1': (0.5, 1e-4, 0, 0), 'Z2': (0.5, 2e-4, 0, 0), 'Z4': (0.5, 4e-4, 0, 0),
        'CB0': (1.0, 0, 90, 0), 'CY2': (1.0, 2e-4, 90, 90), 'CZ2': (1.0, 2e-4, 0, 0)}
A1397 = {'Z1': 1.76139, 'Z2': 1.79496, 'Z4': 1.81332, 'CZ2': 1.00000}
def fh(th, ph):
    t, p = math.radians(th), math.radians(ph); return np.array([math.sin(t) * math.cos(p), math.sin(t) * math.sin(p), math.cos(t)])
def pred(F, L0):
    e = math.sqrt(max(0.0, 1 - L0 * L0)); return (17 - 3 * (e * F[0]) ** 2 - 9 * (L0 * F[2]) ** 2) / 8
def read(name):
    d = {}
    for line in open(os.path.join(H, 'out', 'runs', name + '.txt')):
        w = line.split()
        if not w or w[0] == '#': continue
        if w[0] == 'meanr': d['m'] = np.array([float(x) for x in w[1:4]])
        if w[0] == 'minL': d['minL'] = float(w[1]); d['dE'] = float(w[6]); d['bil'] = float(w[8])
        if w[0] == 'window': d['win'] = (float(w[1]), float(w[2])); d['N'] = int(w[6])
    return d
P = []; p = P.append; D = {k: read(k) for k in RUNS}; al = {}
for k, (L0, F, th, ph) in RUNS.items():
    d = D[k]
    if F == 0:
        ref = np.array([-1.5 * math.sqrt(1 - L0 * L0), 0, 0]); d['dev'] = np.linalg.norm(d['m'] - ref)
        p(f'{k}: L0 {L0}: <r> ({d["m"][0]:+.9f}, {d["m"][1]:+.2e}, {d["m"][2]:+.2e}); odchylenie {d["dev"]:.2e}; okno {d["win"][0]:.0f} .. {d["win"][1]:.0f}; '
          f'dE {d["dE"]:+.2e}; dwuliniowa {d["bil"]:.1e}; min|L| {d["minL"]:.3e}')
B = {0.5: D['B0']['m'], 1.0: D['CB0']['m']}
for k, (L0, F, th, ph) in RUNS.items():
    if F == 0: continue
    d = D[k]; Fh = fh(th, ph); al[k] = -((d['m'] - B[L0]) @ Fh) / F; pr = pred(Fh, L0)
    p(f'{k}: L0 {L0} F {F:.0e} F^ ({Fh[0]:+.0f},{Fh[1]:+.0f},{Fh[2]:+.0f}): N {d["N"]}; okno {d["win"][0]:.0f} .. {d["win"][1]:.0f}; alpha {al[k]:+.5f} j.a.; '
      f'przewidywanie {pr:.5f}; stosunek {al[k] / pr:.4f}; min|L| {d["minL"]:.3e}; dE {d["dE"]:+.2e}; dwuliniowa {d["bil"]:.1e}'
      + (f'; 1397 {A1397[k]:.5f} (roznica {100 * (al[k] / A1397[k] - 1):+.2f} %)' if k in A1397 else ''))
K1 = D['B0']['dev'] <= 2e-5 and D['CB0']['dev'] <= 2e-5 and all(abs(D[k]['dE']) <= 1e-8 and D[k]['bil'] <= 1e-8 for k in RUNS)
K2 = all(abs(al[k] / A1397[k] - 1) <= 0.01 for k in A1397)
S1 = all(abs(al[k] / pred(fh(RUNS[k][2], RUNS[k][3]), RUNS[k][0]) - 1) <= 0.05 for k in ('X2', 'Y2', 'CY2'))
S2 = True
for o in 'XYZ':
    v = [al[o + s] for s in '124']; sp = (max(v) - min(v)) / abs(np.mean(v))
    if o in 'XY': S2 = S2 and sp <= 0.05
    p(f'liniowosc {o}: {v[0]:.5f} {v[1]:.5f} {v[2]:.5f} rozrzut {100 * sp:.2f} %')
av = (al['X2'] + al['Y2'] + al['Z2']) / 3; avc = (2 * al['CY2'] + al['CZ2']) / 3
p(f'srednia po orientacjach L = 1/2: {av:.5f} j.a. (przewidywanie 1,9375); okrag L = 1: {avc:.5f} (1,75)')
p(f'wobec pomiaru 4,503(49): L = 1/2 {av / 4.503:.4f} x (z {(av - 4.503) / 0.049:+.1f}); okrag {avc / 4.503:.4f} x; wobec 4,0(1,3): z {(av - 4.0) / 1.3:+.2f}')
S3 = abs(av / 4.503 - 1) <= 0.10
for n, v in (('K1 (kontrola)', K1), ('K2', K2), ('S1', S1), ('S2', S2), ('S3 (GLOWNA)', S3)): p(f'{n}: {"TAK" if v else "NIE"}')
open(OUT, 'w').write('\n'.join(P) + '\n'); print('\n'.join(P))
