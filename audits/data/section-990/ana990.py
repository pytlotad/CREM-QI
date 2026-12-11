# Audit 990: rules H990r, m, z + report (pre-registered in prereg990.txt).  Written after the prereg, during the runs.
# Overlap U = |<mode|copy>|^2 / (<mode|mode><copy|copy>) on the copy grid (plane), modes psi_{n,l,m=l}(r, z=0) = R_nl(r) e^{i l phi}, a = 1 / mu.
import os, io, math, tarfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
MP = 1836.15267343
CH = [('F0', 'P_F_H_F0', MP / (MP + 1)), ('F1', 'P_F_H_F1', MP / (MP + 1)), ('pPs', 'P_P_P_pPs', 0.5), ('oPs', 'P_P_P_oPs', 0.5)]
MODES = {'1s': (1, 0), '2s': (2, 0), '2p': (2, 1), '3s': (3, 0), '3p': (3, 1), '3d': (3, 2)}
def R(n, l, r, a):
    x = r / a
    if (n, l) == (1, 0): return np.exp(-x)
    if (n, l) == (2, 0): return (1 - x / 2) * np.exp(-x / 2)
    if (n, l) == (2, 1): return x * np.exp(-x / 2)
    if (n, l) == (3, 0): return (1 - 2 * x / 3 + 2 * x * x / 27) * np.exp(-x / 3)
    if (n, l) == (3, 1): return x * (1 - x / 6) * np.exp(-x / 3)
    if (n, l) == (3, 2): return x * x * np.exp(-x / 3)
def header(lines):
    for l in lines:
        if l.startswith('# 871 '): t = l.split(); return float(t[t.index('BOX') + 1]), float(t[t.index('DX') + 1])
def subdiv(lines):
    for l in lines:
        if l.startswith('# 977 RADSUB'): return int(l.split()[3])
    return 1
def grid_copy(dump_lines, box, dxc):
    ng = int(round(2 * box / dxc)) + 1; F = np.zeros((ng, ng), complex)
    for l in dump_lines[1:]:
        x, y, a, b = map(float, l.split()); i = int(round((x + box) / dxc)); j = int(round((y + box) / dxc)); F[i, j] += complex(a, b)
    xs = -box + dxc * np.arange(ng); X, Y = np.meshgrid(xs, xs, indexing='ij'); return F, X, Y
def U(F, X, Y, n, l, a):
    r = np.hypot(X, Y); ph = np.arctan2(Y, X); M = R(n, l, r, a) * np.exp(1j * l * ph)
    return abs(np.vdot(M, F)) ** 2 / (np.vdot(M, M).real * np.vdot(F, F).real)
def proj(F, X, Y, l, NA=72):
    ng = F.shape[0]; box = -X[0, 0]; dxc = X[1, 0] - X[0, 0]; H = np.zeros_like(F)
    for k in range(NA):
        al = 2 * math.pi * k / NA; c, s = math.cos(al), math.sin(al); xs, ys = c * X + s * Y, -s * X + c * Y
        I = np.rint((xs + box) / dxc).astype(int); J = np.rint((ys + box) / dxc).astype(int); ok = (I >= 0) & (J >= 0) & (I < ng) & (J < ng)
        G = np.zeros_like(F); G[ok] = F[I[ok], J[ok]]; H += np.exp(1j * l * al) * G
    return H / NA
def load_arch(sec, member_txt, member_dumps):
    with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz')) as t:
        txt = io.TextIOWrapper(t.extractfile(member_txt)).readlines(); dumps = [io.TextIOWrapper(t.extractfile(m)).readlines() for m in member_dumps]
    return txt, dumps
def load_out(name):
    txt = open(os.path.join(O, name + '.txt')).readlines(); dumps = [open(os.path.join(O, f'{name}.{k}')).readlines() for k in (0, 1)]; return txt, dumps
RES = {}
for cons in ('A', 'B'):
    for ch, pre, mu in CH:
        a = 1.0 / mu; short = pre.split('_')[-1]
        for st in ('1s', '2s', '2p'):
            if st == '1s':
                if cons == 'A': txt, dumps = load_arch('978', f'runs/q100s2_S_{pre}_n1_L1_q10_k10.txt', [f'runs/q100s2_S_{short}.{k}' for k in (0, 1)])
                else: txt, dumps = load_arch('984', f'runs/R_S_{pre}_n1_L1_q10_k10.txt', [f'runs/R_S_{short}.{k}' for k in (0, 1)])
            else:
                nm = f"C{cons}_{'L' if st == '2s' else 'P'}_{pre}_n2_{'L1_q10_k40' if st == '2s' else 'L3_q10_k10'}"
                if not os.path.exists(os.path.join(O, nm + '.txt')): print(f"  brak {nm}"); continue
                txt, dumps = load_out(nm)
            box, dx = header(txt); dxc = dx / subdiv(txt); n, l = MODES[st]
            us, mats, uproj = [], [], []
            for dmp in dumps:
                F, X, Y = grid_copy(dmp, box, dxc)
                us.append(U(F, X, Y, n, l, a)); mats.append({m: U(F, X, Y, *MODES[m], a) for m in MODES})
                uproj.append(U(proj(F, X, Y, l), X, Y, n, l, a))
            RES[(cons, ch, st)] = dict(u=us, mat={m: float(np.mean([mm[m] for mm in mats])) for m in MODES}, up=float(np.mean(uproj)))
print("=== H990r: rownanie pola 743 wyprowadzone z dynamiki modelu -- UZUPELNIENIE (ocena z zapisow) ===")
print("=== pomiar: U kopii (n, l) z modem psi_{n,l,m=l} (zrzuty 4000 / 8000), U po rzucie P_l, macierz U z modami 1s 2s 2p 3s 3p 3d ===")
for cons in ('A', 'B'):
    print(f"  --- konstrukcja {'A (faza dzialania)' if cons == 'A' else 'B (faza l theta + fala radialna)'} ---")
    for ch, pre, mu in CH:
        for st in ('1s', '2s', '2p'):
            q = RES.get((cons, ch, st))
            if q is None: continue
            print(f"  {ch:3s} {st}: U {q['u'][0]:.4f} / {q['u'][1]:.4f} | po P_l {q['up']:.4f} | " + ' '.join(f"{m} {q['mat'][m]:.3f}" for m in MODES))
okm = {}; okz = {}
for ch, pre, mu in CH:
    okm[ch] = all((('B', ch, st) in RES) and np.mean(RES[('B', ch, st)]['u']) >= 0.9 for st in ('1s', '2s', '2p'))
    okz[ch] = all((('B', ch, st) in RES) and abs(RES[('B', ch, st)]['u'][0] - RES[('B', ch, st)]['u'][1]) <= 0.02 for st in ('1s', '2s', '2p'))
print("=== H990m (GLOWNA M): konstrukcja B, U >= 0,9 dla 1s, 2s, 2p ===\n  " + '; '.join(f"{ch} " + ' '.join(f"{st} {np.mean(RES[('B', ch, st)]['u']):.3f}" for st in ('1s', '2s', '2p') if ('B', ch, st) in RES) for ch, *_ in CH))
print("H990m (GLOWNA M): " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okm.items()) + f" -> {'TAK' if all(okm.values()) else 'NIE'}")
print("=== H990z: U z dwoch zrzutow zgodne do 0,02 (B) ===\nH990z: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okz.items()) + f" -> {'TAK' if all(okz.values()) else 'NIE'}")
