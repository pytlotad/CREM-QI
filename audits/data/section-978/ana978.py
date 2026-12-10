# Audit 978: rules H978m, k, s + report (pre-registered in prereg978.txt).  Written after the prereg, during the runs.  Pure beat as ../section-977/ana977.py.
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
AU_S = 2.4188843265857e-17; CR = 137.035999177; NF, NR = 2, 8; K = NF * NR; QM_D = 0.7449
CF = [('q75s2', 0.75, 2), ('q100s2', 1.0, 2)]
F977 = {0.125: {'F0': 0.219397, 'F1': 0.219404, 'pPs': 0.867189, 'oPs': 0.868371, '2s': 0.328404},   # ../section-977/out/ana977.txt (finest grid per q)
        0.25: {'F0': 0.566409, 'F1': 0.566420, 'pPs': 2.275283, 'oPs': 2.277889, '2s': 0.491574},
        0.5: {'F0': 0.685019, 'F1': 0.685039, 'pPs': 2.772445, 'oPs': 2.777410, '2s': 0.602436}}
REF = {(0.25, 1): {'F0': 0.469101, 'F1': 0.469114, 'pPs': 2.122905, 'oPs': 2.125997, '2s': 0.483510},   # ../section-976/out/ana976.txt
       (0.5, 1): {'F0': 0.540867, 'F1': 0.540890, 'pPs': 2.444177, 'oPs': 2.452393, '2s': 0.597616},
       (1.0, 1): {'F0': 0.431177, 'F1': 0.431173, 'pPs': 1.956329, 'oPs': 1.948563, '2s': 1.373478}}   # ../section-975/out/ana975.txt
CH = [('F0', 'P_P_F_H_F0_n2_L3_q10_k10', 1.6), ('F1', 'P_P_F_H_F1_n2_L3_q10_k10', 1.6), ('pPs', 'P_P_P_P_pPs_n2_L3_q10_k10', 3.19),
      ('oPs', 'P_P_P_P_oPs_n2_L3_q10_k10', 3.19), ('2s', 'L_P_F_H_F0_n2_L1_q10_k40', None)]
def parse(nm):
    p = os.path.join(O, nm + '.txt')
    if not os.path.exists(p): return None
    r9, seed, C = [], None, None
    for l in open(p):
        if l.startswith('# 969 RD'): r9.append([float(x) for x in l.split()[3:]])
        elif l.startswith('# 968 SEED'): t = l.split(); seed = dict(t=float(t[4]), E1=float(t[6]), E2=float(t[8]))
        elif l.startswith('# 871 '): t = l.split(); C = float(t[t.index('C') + 1])
    return dict(r9=r9, seed=seed, C=C)
def beat(r, k):
    ts = r['seed']['t']; w0 = r['seed']['E2'] - r['seed']['E1']; rows = [row for row in r['r9'] if row[0] >= ts and len(row) == 2 + 6 * K]
    t = np.array([row[0] for row in rows]); g = lambda c, kk: np.array([row[2 + 3 * kk + c] for row in rows])
    p1 = g(2, k); nrm = 2 * np.sqrt(p1 * (1 - p1)); bx = (g(0, k) - g(0, K + k)) / nrm; by = (g(1, k) - g(1, K + k)) / nrm; tt = t - t[0]
    def pw(w):
        M = np.c_[np.ones_like(tt), np.cos(w * tt), np.sin(w * tt)]; cx = np.linalg.lstsq(M, bx, rcond=None)[0]; cy = np.linalg.lstsq(M, by, rcond=None)[0]
        return (cx[1] ** 2 + cx[2] ** 2 + cy[1] ** 2 + cy[2] ** 2) / 4
    ws = np.linspace(0.8 * w0, 1.2 * w0, 801); P = np.array([pw(w) for w in ws]); i = int(np.argmax(P))
    return dict(wp=ws[i], d2=P[i], w0=w0)

R = {}
print("=== pomiar: <|d12|^2>_k po zrzutach (t = 4000, 8000), M(q, 2) ===")
for ch, base, ref in CH:
    for cn, q, sb in CF:
        r = parse(f'{cn}_{base}')
        if r is None or r['seed'] is None: print(f"  {ch} {cn}: brak"); continue
        res = [beat(r, k) for k in range(K)]; per = [float(np.mean([res[f * NR + a]['d2'] for a in range(NR)])) for f in range(NF)]
        m = float(np.mean(per)); R[(ch, q)] = dict(m=m, per=per, w=float(np.mean([x['wp'] for x in res])), w0=res[0]['w0'], C=r['C'])
        x = R[(ch, q)]; print(f"  {ch:3s} q {q:.2f}: " + ' '.join(f"{v:.5f}" for v in per) + f" | M {m:.6f} | M_k1 / M_k0 {per[1] / per[0]:.4f} | w / (E2 - E1) {x['w'] / x['w0']:.5f}")
H = ['F0', 'F1', 'pPs', 'oPs']; g = lambda c, q: R[(c, q)]['m'] if (c, q) in R else float('nan')
okm = {c: F977[0.5][c] < g(c, 0.75) < g(c, 1.0) for c in H}
print("=== H978m: M(1/2, 2) < M(3/4, 2) < M(1, 2) ===\n  " + ', '.join(f"{c} {F977[0.5][c]:.4f} < {g(c, 0.75):.4f} < {g(c, 1.0):.4f}" for c in H))
print("H978m: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okm.items()) + f" -> {'TAK' if all(okm.values()) else 'NIE'}")
def tau(c, m):
    x = R[(c, 1.0)]; A = 4 * x['w'] ** 3 * m / (3 * x['C'] ** 3); return (1 / A * AU_S * 1e9) * (CR / x['C']) ** 3
okk = {c: (c, 1.0) in R and 0.9 <= tau(c, g(c, 1.0)) / 1.6 <= 1.1 for c in ('F0', 'F1')}
print("=== H978k (GLOWNA K): tau 2p wodoru przy q 1 w [0,9; 1,1] x 1,600 ns ===\n  " + ', '.join(f"{c} {tau(c, g(c, 1.0)):.4f} ns = {tau(c, g(c, 1.0)) / 1.6:.4f} x" for c in ('F0', 'F1') if (c, 1.0) in R))
print("H978k (GLOWNA K): " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in okk.items()) + f" -> {'TAK' if all(okk.values()) else 'NIE'}")
oks = {f'{a}/{b} q {q}': 3.8 <= g(a, q) / g(b, q) <= 4.2 for q in (0.75, 1.0) for a, b in (('pPs', 'F0'), ('oPs', 'F1'))}
print("=== H978s: Ps / wodor w [3,8; 4,2] przy q 3/4 i 1 ===\n  " + ', '.join(f"{k} {g(k.split('/')[0], float(k.split()[-1])) / g(k.split('/')[1].split()[0], float(k.split()[-1])):.4f}" for k in oks))
print("H978s: " + ', '.join(f"{k} {'T' if v else 'N'}" for k, v in oks.items()) + f" -> {'TAK' if all(oks.values()) else 'NIE'}")
print("=== RAPORT ===")
for c in H + ['2s']:
    if (c, 1.0) in R: print(f"  {c:3s}: M(1, 2) / M(1, 1) (975) = {g(c, 1.0) / REF[(1.0, 1)][c]:.4f}")
QS = [0.125, 0.25, 0.5, 0.75, 1.0]
for ch, base, ref in CH:
    if (ch, 1.0) not in R: continue
    ms = [F977[q][ch] if q in F977 else g(ch, q) for q in QS]; sc = 2 if ch in ('pPs', 'oPs') else 1
    if ref:
        ts = [tau(ch, m) for m in ms]
        print(f"  {ch:3s} krzywa q 1/8 .. 1: M " + ' '.join(f"{m:.4f}" for m in ms) + " | d " + ' '.join(f"{math.sqrt(m) / sc / QM_D:.3f}" for m in ms) + " | tau / ref " + ' '.join(f"{t / ref:.3f}" for t in ts))
        Ms = ms[0] * ts[0] / ref   # M at which tau = ref
        qs = None
        for i in range(len(QS) - 1):
            a, b = math.log(ms[i]), math.log(ms[i + 1])
            if (a - math.log(Ms)) * (b - math.log(Ms)) <= 0 and a != b: qs = QS[i] + (QS[i + 1] - QS[i]) * (math.log(Ms) - a) / (b - a); break
        print(f"      q* (tau = {ref} ns) = " + (f"{qs:.4f} -> sigma = {qs:.4f} W = {qs * (2.0 if sc == 1 else 4.0) * (1 if sc == 1 else 0.5):.4f} a0 / mu" if qs else 'brak w zakresie'))
    else:
        print(f"  2s  krzywa M " + ' '.join(f"{m:.4f}" for m in ms) + " | 2s / 2p F0 " + ' '.join(f"{m / (F977[q]['F0'] if q in F977 else g('F0', q)):.3f}" for q, m in zip(QS, ms)))
for q in (0.75, 1.0):
    print(f"  q {q:.2f}: F1 / F0 {g('F1', q) / g('F0', q):.4f}, oPs / pPs {g('oPs', q) / g('pPs', q):.4f}")
