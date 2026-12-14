# Audit 1072: map of the level residual R = D - R_ref vs eccentricity and n from archives (rules in prereg1072.txt); windows 30-100 %.
import os, math, tarfile, numpy as np
D1072 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D1072, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D1072
_load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
AI = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', 'p912_proton_A.txt'))}['alpha_inv']; s2 = (137.0 / AI) ** 2
MHZ = lambda x: s2 * x * HA_MHZ; MZ2E = lambda x: x / HA_MHZ * HA_EV * 1e6
ARC = {}
def arc(sec):
    if sec in ARC: return ARC[sec]
    d = {}
    with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz'), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if b.endswith('.txt'): d[b[:-4]] = tf.extractfile(m).read().decode().splitlines()
    ARC[sec] = d; return d
KV = {'k05': 0.5, 'k10': 1.0, 'k20': 2.0, 'k40': 4.0, 'k80': 8.0}
def lev(lines, Li):
    h, c, st = load(lines); M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M
    ok = np.isfinite(c['EJ']) & np.isfinite(c['J_tot']); last = int(np.where(ok)[0][-1]) + 1; w = []
    for i in range(3, 10):
        a, b = i * last // 10, (i + 1) * last // 10; J = c['J_tot'][a:b].mean(); E = c['EJ'][a:b].mean()
        w.append(E + mu / (2 * J * J) - Rref(mu, M, h['C'], J, Li))
    w = np.array(w); return w.mean(), w.std(ddof=1) / math.sqrt(len(w)), st, last
def ser(sec, fmt, Li, kts):
    rs = [(KV[kt],) + lev(arc(sec)[fmt.format(k=kt)], Li) for kt in kts]
    k = np.array([r[0] for r in rs]); y = np.array([r[1] for r in rs]); s = np.array([r[2] for r in rs])
    p, cv = np.polyfit(k, y, 1, w=1 / s, cov='unscaled'); return dict(R=p[1], sR=math.sqrt(cv[1, 1]), rs=rs)
K3, K8 = ('k05', 'k10', 'k20'), ('k20', 'k40', 'k80')
SER = [  # (label, n, L, channel, sec, fmt, kts)
    ('n1 L1/2', 1, 0.5, 'Z', '943', 'HN_P_Q_H_Z_n1_L1_q10_{k}', K3), ('n1 L1/2', 1, 0.5, 'F0', '943', 'HN_P_F_H_F0_n1_L1_q10_{k}', K3), ('n1 L1/2', 1, 0.5, 'F1', '943', 'HN_P_F_H_F1_n1_L1_q10_{k}', K3),
    ('n2 L1/2', 2, 0.5, 'Z', '943', 'HN_P_Q_H_Z_n2_L1_q10_{k}', K8), ('n2 L1/2', 2, 0.5, 'F0', '943', 'HN_P_F_H_F0_n2_L1_q10_{k}', K8), ('n2 L1/2', 2, 0.5, 'F1', '943', 'HN_P_F_H_F1_n2_L1_q10_{k}', K8),
    ('n2 L3/2', 2, 1.5, 'Z', '947', 'B_P_Q_H_Z_n2_L3_q10_{k}', K3), ('n2 L3/2', 2, 1.5, 'F0', '947', 'B_P_F_H_F0_n2_L3_q10_{k}', K3), ('n2 L3/2', 2, 1.5, 'F1', '947', 'B_P_F_H_F1_n2_L3_q10_{k}', K3),
    ('n2 L2 SPHI', 2, 2.0, 'F0', '1065', 'H3_P_F_H_F0_n2_L4_q10_{k}', K3), ('n2 L2 SPHI', 2, 2.0, 'F1', '1065', 'H3_P_F_H_F1_n2_L4_q10_{k}', K3),
    ('n2 L1 SPHI', 2, 1.0, 'F0', '1065', 'H1_P_F_H_F0_n2_L2_q10_{k}', K3), ('n2 L1 SPHI', 2, 1.0, 'F1', '1065', 'H1_P_F_H_F1_n2_L2_q10_{k}', K3),
    ('n3 L5/2', 3, 2.5, 'Z', '1059', 'Z_P_Q_H_Z_n3_L5_q10_{k}', K3),
    ('n3 L3 SPHI', 3, 3.0, 'F0', '1069', 'H5_P_F_H_F0_n3_L6_q10_{k}', K3), ('n3 L3 SPHI', 3, 3.0, 'F1', '1069', 'H5_P_F_H_F1_n3_L6_q10_{k}', K3),
    ('n3 L2 SPHI', 3, 2.0, 'F0', '1069', 'H3_P_F_H_F0_n3_L4_q10_{k}', K3), ('n3 L2 SPHI', 3, 2.0, 'F1', '1069', 'H3_P_F_H_F1_n3_L4_q10_{k}', K3)]
T = {}
pr('=== R = D - R_ref (k -> 0, okna 30-100 %) ===')
for lab, n, L, ch, sec, fmt, kts in SER:
    g = ser(sec, fmt, L, kts); e = math.sqrt(max(0.0, 1 - (L / n) ** 2)); T[(lab, ch)] = dict(g, n=n, L=L, e=e)
    pr(f"  {lab:11s} {ch:2s} e {e:.3f}: R {MHZ(g['R']):+9.3f} +- {MHZ(g['sR']):.3f} MHz ({MZ2E(MHZ(g['R'])):+.4f} ueV) | per k " +
       ' / '.join(f"{MHZ(r[1]):+.2f}+-{MHZ(r[2]):.2f}" for r in g['rs']) + f" | cykle {[r[4] for r in g['rs']]} | STOP {[r[3] for r in g['rs'] if r[3]]}")
def avg(lab, chs=('F0', 'F1')):
    v = [T[(lab, c)] for c in chs]; return np.mean([x['R'] for x in v]), math.sqrt(sum(x['sR'] ** 2 for x in v)) / len(v)
pr('=== H1072e (GLOWNA E): n 3 ===')
a, b, c = avg('n3 L3 SPHI'), (T[('n3 L5/2', 'Z')]['R'], T[('n3 L5/2', 'Z')]['sR']), avg('n3 L2 SPHI')
z1 = (b[0] - a[0]) / math.hypot(a[1], b[1]); z2 = (c[0] - b[0]) / math.hypot(b[1], c[1]); oke = z1 > 2 and z2 > 2
pr(f"  kolowa {MHZ(a[0]):+.3f} +- {MHZ(a[1]):.3f} | L 5/2 Z {MHZ(b[0]):+.3f} +- {MHZ(b[1]):.3f} | L 2 {MHZ(c[0]):+.3f} +- {MHZ(c[1]):.3f} MHz | roznice {z1:+.1f} / {z2:+.1f} sigma")
pr(f"H1072e: {'TAK' if oke else 'NIE'}")
pr('=== H1072n (GLOWNA N): n 2, k 0,5 / 1 / 2 ===')
v = {k: T[k]['R'] for k in T if T[k]['n'] == 2 and k[0] != 'n2 L1/2'}; sp = MHZ(max(v.values()) - min(v.values())); okn = sp <= 3
pr('  ' + ' | '.join(f"{k[0]} {k[1]} {MHZ(x):+.2f}" for k, x in v.items()) + f" | pasmo {sp:.2f} MHz")
pr(f"H1072n: {'TAK' if okn else 'NIE'}")
pr('=== H1072s: F0 / F1 wobec Z na tej samej orbicie ===')
oks = True
for lab in ('n1 L1/2', 'n2 L3/2'):
    for ch in ('F0', 'F1'):
        d = MHZ(T[(lab, ch)]['R'] - T[(lab, 'Z')]['R']); ok = abs(d) <= 2; oks &= ok; pr(f"  {lab} {ch} - Z {d:+.3f} MHz {'T' if ok else 'N'}")
pr(f"H1072s: {'TAK' if oks else 'NIE'}")
pr('=== H1072c: kolowe n 3 / n 2 ===')
r3, r2 = avg('n3 L3 SPHI'), avg('n2 L2 SPHI'); q = r3[0] / r2[0]; okc = abs(q - (2 / 3) ** 3) <= 0.05
pr(f"  R(n 3) / R(n 2) = {q:.4f} (1/n^3: 0,2963) {'T' if okc else 'N'}")
pr(f"H1072c: {'TAK' if okc else 'NIE'}")
pr('=== RAPORT: dopasowania (Z i srednie F; n 2 L 1/2 z k 2/4/8) ===')
pts = []
for lab in dict.fromkeys(k[0] for k in T):
    chs = [k[1] for k in T if k[0] == lab]; r = avg(lab, chs); t0 = T[(lab, chs[0])]; pts.append((t0['n'], t0['e'], r[0], r[1], lab))
for nn in (1, 2, 3):
    p = [x for x in pts if x[0] == nn]; pr(f"  n {nn}: " + ' | '.join(f"{x[4]} e {x[1]:.3f} R {MHZ(x[2]):+.2f}+-{MHZ(x[3]):.2f}" for x in sorted(p, key=lambda x: x[1])))
    if len(p) >= 2:
        A = np.array([[1, x[1] ** 2] for x in p]); y = np.array([x[2] for x in p]); w = np.array([1 / x[3] for x in p])
        cf, *_ = np.linalg.lstsq(A * w[:, None], y * w, rcond=None); pr(f"     R = a + b e^2: a {MHZ(cf[0]):+.2f} MHz, b {MHZ(cf[1]):+.2f} MHz; reszty " + ' '.join(f"{MHZ(yy - cf[0] - cf[1] * x[1] ** 2):+.2f}" for x, yy in zip(p, y)))
A = np.array([[1 / x[0] ** 3, x[1] ** 2 / x[0] ** 3] for x in pts]); y = np.array([x[2] for x in pts]); w = np.array([1 / x[3] for x in pts])
cf, *_ = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)
pr(f"  wspolnie R = (a + b e^2)/n^3: a {MHZ(cf[0]):+.2f} MHz, b {MHZ(cf[1]):+.2f} MHz; reszty " + ' '.join(f"{x[4]} {MHZ(yy - (cf[0] + cf[1] * x[1] ** 2) / x[0] ** 3):+.2f}" for x, yy in zip(pts, y)))
pr('=== WERDYKTY ===')
for k, v_ in (('e', oke), ('n', okn), ('s', oks), ('c', okc)): pr(f"H1072{k}: {'TAK' if v_ else 'NIE'}")
