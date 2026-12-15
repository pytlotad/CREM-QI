# Audit 1089: rules H1089i, m, b, e (prereg1089.txt).  Archives 1087, 1065, 1056, 885 extracted to $SCR; offline field model runs/gridmodel.py.
import os, sys, math, tarfile, numpy as np, warnings
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D); import gridmodel as gm, lockmodel as lm
warnings.filterwarnings('ignore')
SCR = os.environ['SCR']; A = os.path.join(D, '..', '..')
OUT = open(os.path.join(D, '..', 'out', 'ana1089.txt'), 'w')
def pr(*a): s = ' '.join(str(x) for x in a); print(s); OUT.write(s + '\n'); OUT.flush()
def ext(sec):
    d = os.path.join(SCR, f'a{sec}')
    if not os.path.isdir(os.path.join(d, 'runs')): os.makedirs(d, exist_ok=True); tarfile.open(os.path.join(A, f'section-{sec}', 'runs', f'runs{sec}.tar.xz')).extractall(d)
    return os.path.join(d, 'runs')
def load(path):
    L = open(path).read().splitlines(); h = {}
    for l in L:
        if l.startswith('# 871 '):
            t = l.split()[2:]; h = {t[i]: t[i + 1] for i in range(0, len(t) - 1, 2)}
    cols = [l for l in L if l.startswith('# k t ')][0][2:].split()
    d = np.array([[float(x) for x in l.split()] for l in L if l.strip() and not l.startswith('#')])
    c = {k: d[:, i] for i, k in enumerate(cols) if i < d.shape[1]}
    return {k: (float(v) if k not in ('MODE', 'CLOCK', 'WDELAY') else int(v)) for k, v in h.items()}, c, any(l.startswith('# STOP') for l in L), any(l.startswith('# 1065 SPHI') for l in L)
def yobs(path, n):
    h, c, stop, sphi = load(path); N = len(c['t']); k0 = int(0.8 * N)
    Jp = c['J_tot'] - ((h['MS1'] * c['Phi1']) if sphi else (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2'])) / (2 * math.pi)
    y = (c['dps'] if 'dps' in c else Jp) - n
    settle = abs(y[int(0.9 * N):].mean() - y[int(0.7 * N):k0].mean())
    return dict(h=h, y=y[k0:].mean(), Jp=Jp[k0:].mean() - n, dps=(c['dps'][k0:].mean() - n) if 'dps' in c else None, settle=settle, ok=settle <= 2e-6 and not stop, N=N, stop=stop)
SETS = [('S3H', 1087, ['H5_P_F_H_F0_n3_L6_q10_k05', 'H5_P_F_H_F0_n3_L6_q10_k10', 'H5_P_F_H_F0_n3_L6_q10_k20', 'H5_P_F_H_F1_n3_L6_q10_k05', 'H5_P_F_H_F1_n3_L6_q10_k10', 'H5_P_F_H_F1_n3_L6_q10_k20'], 3, None),
        ('S2H', 1065, ['H3_P_F_H_F0_n2_L4_q10_k05', 'H3_P_F_H_F0_n2_L4_q10_k10', 'H3_P_F_H_F0_n2_L4_q10_k20', 'H3_P_F_H_F1_n2_L4_q10_k05', 'H3_P_F_H_F1_n2_L4_q10_k10', 'H3_P_F_H_F1_n2_L4_q10_k20', 'C3_P_F_H_F0_n2_L4_q10_k10', 'C3_P_F_H_F1_n2_L4_q10_k10'], 2, None),
        ('B3H', 1056, ['O_H3_F0', 'O_H3_F1', 'U_H3_F0', 'U_H3_F1'], 3, None), ('B3P', 1056, ['O_P3_pPs', 'O_P3_oPs', 'U_P3_pPs', 'U_P3_oPs'], 3, None),
        ('B2P', 1056, ['C_O_P2_pPs'], 2, None), ('B1', 885, ['S0_H_F0', 'S0_H_F1', 'S0_P_pPs', 'S0_P_oPs'], 1, None),
        ('E3', 1087, ['H3_P_F_H_F0_n3_L4_q10_k05', 'H3_P_F_H_F0_n3_L4_q10_k10', 'H3_P_F_H_F0_n3_L4_q10_k20', 'H3_P_F_H_F1_n3_L4_q10_k05', 'H3_P_F_H_F1_n3_L4_q10_k10', 'H3_P_F_H_F1_n3_L4_q10_k20'], 3, 2.0),
        ('E2', 1065, ['H1_P_F_H_F0_n2_L2_q10_k05', 'H1_P_F_H_F0_n2_L2_q10_k10', 'H1_P_F_H_F0_n2_L2_q10_k20', 'H1_P_F_H_F1_n2_L2_q10_k05', 'H1_P_F_H_F1_n2_L2_q10_k10', 'H1_P_F_H_F1_n2_L2_q10_k20'], 2, 1.0),
        ('E2K', 1065, ['K_P_F_H_F0_n2_L3_q10_k10'], 2, 1.5)]
MC = {}
def model(n, L, h):
    mu = h['M1'] * h['M2'] / (h['M1'] + h['M2']); key = (n, L, round(mu, 12), h['W'], h['DX'], h['GAM'], h['H'], h['TAUEX'], h['BOX'])
    if key not in MC:
        if L is None: MC[key] = gm.Ring(n, mu, h['W'], h['DX'], h['GAM'], H=h['H'], TAUEX=h['TAUEX'], BOX=h['BOX']).lock()
        else: MC[key] = gm.Orbit(n, L, mu, h['W'], h['DX'], h['GAM'], H=h['H'], TAUEX=h['TAUEX'], BOX=h['BOX']).lock()
    return MC[key], mu
V = {}; ROWS = {}
pr('=== per bieg: y_obs (dps - n albo J_p - n, ostatnie 20 %), y_pred (model siatkowy), roznica, tolerancja, ustalenie ===')
for nm, sec, runs, n, L in SETS:
    R = ext(sec); okset = True; rows = []
    for r in runs:
        o = yobs(os.path.join(R, r + '.txt'), n); yp, mu = model(n, L, o['h'])
        tol = max(3e-6, (0.10 if L else 0.03) * abs(yp)); good = abs(o['y'] - yp) <= tol
        if o['ok']: okset &= good
        rows.append((r, o, yp)); pr(f"  {nm:4s} {r:28s} y_obs {o['y']:+.4e} y_pred {yp:+.4e} roznica {o['y'] - yp:+.2e} tol {tol:.1e} {'T' if good else 'N'}"
           f" | ustal. {o['settle']:.1e} {'ok' if o['ok'] else 'NIEUSTALONY'} | MS {o['h']['MS1']:+.1f} {o['h']['MS2']:+.1f} KAPPA {o['h']['KAPPA']:.3e} cykli {o['N']}")
    V[nm] = okset and any(o['ok'] for _, o, _ in rows); ROWS[nm] = rows
    pr(f"  {nm}: {'T' if V[nm] else 'N'} (ustalonych {sum(o['ok'] for _, o, _ in rows)} / {len(rows)}; srednia y_obs {np.mean([o['y'] for _, o, _ in rows]):+.4e})")
pr('=== H1089i: |dps - J_p| w biegach z dps (S3H, S2H) ===')
oki = True
for nm in ('S3H', 'S2H'):
    for r, o, _ in ROWS[nm]:
        d = abs(o['dps'] - o['Jp']); oki &= d <= 2e-8; pr(f"  {r}: |dps - J_p| {d:.2e}")
H = {'i': oki, 'm': V['S3H'] and V['S2H'], 'b': all(V[k] for k in ('B3H', 'B3P', 'B2P', 'B1')), 'e': all(V[k] for k in ('E3', 'E2', 'E2K'))}
pr(f"H1089i: {'TAK' if H['i'] else 'NIE'}"); pr(f"H1089m (GLOWNA M): {'TAK' if H['m'] else 'NIE'}"); pr(f"H1089b: {'TAK' if H['b'] else 'NIE'}"); pr(f"H1089e: {'TAK' if H['e'] else 'NIE'}")
pr('=== RAPORT: model wiodacy / ciagly / siatkowy (kolowe) ===')
for nm, sec, runs, n, L in SETS:
    if L is not None: continue
    h = ROWS[nm][0][1]['h']; mu = h['M1'] * h['M2'] / (h['M1'] + h['M2']); a = n * n / mu
    try: cont = lm.lock(n, mu, h['W'], h['GAM'])
    except Exception as ex: cont = float('nan')
    pr(f"  {nm}: n {n} mu {mu:.6f} W {h['W']} DX {h['DX']} a {a:.4f} (n W / a)^2 {(n * h['W'] / a) ** 2:.5f} | wiodacy {lm.lead(n, mu, h['W'], h['GAM']):+.4e} ciagly {cont:+.4e} siatkowy {MC[[k for k in MC if k[0] == n and k[1] is None and abs(k[2] - mu) < 1e-9 and k[3] == h['W']][0]]:+.4e}")
pr('=== RAPORT: zbieznosc numeryczna (S3H, S2H): NP x 2, H x 2 ===')
for nm in ('S3H', 'S2H'):
    h = ROWS[nm][0][1]['h']; n = 3 if nm == 'S3H' else 2; mu = h['M1'] * h['M2'] / (h['M1'] + h['M2']); kw = dict(TAUEX=h['TAUEX'], BOX=h['BOX'])
    b0 = gm.Ring(n, mu, h['W'], h['DX'], h['GAM'], H=h['H'], **kw).lock(); b1 = gm.Ring(n, mu, h['W'], h['DX'], h['GAM'], H=h['H'], NP=512, **kw).lock(); b2 = gm.Ring(n, mu, h['W'], h['DX'], h['GAM'], H=2 * h['H'], **kw).lock()
    pr(f"  {nm}: baza {b0:+.5e} | NP 512 {b1:+.5e} ({b1 - b0:+.1e}) | H x 2 {b2:+.5e} ({b2 - b0:+.1e})")
pr('=== RAPORT: prognoza przy GAM / 2, GAM / 4 (wodor n 3 kolowa, parametry S3H; do pozniejszych biegow) ===')
h = ROWS['S3H'][0][1]['h']; mu = h['M1'] * h['M2'] / (h['M1'] + h['M2'])
for f in (1, 0.5, 0.25): pr(f"  GAM {h['GAM'] * f:.2e}: y_pred {gm.Ring(3, mu, h['W'], h['DX'], h['GAM'] * f, H=h['H'], TAUEX=h['TAUEX'], BOX=h['BOX']).lock():+.4e} | wiodacy {lm.lead(3, mu, h['W'], h['GAM'] * f):+.4e}")
pr('=== RAPORT: wplyw na rozszczepienie 3D (R_ref w punktach blokady; L eliptycznej poza modelem) ===')
from mpmath import mp, mpf, sqrt as msqrt
mp.dps = 30; M1 = mpf('1836.15267343'); MUm = M1 / (M1 + 1); Cm = mpf(137); am = 1 / Cm; HA = mpf('6.579683920502e9') * (137 / mpf('137.035999177')) ** 2
ES = lambda Jr, L_: MUm * Cm ** 2 * ((1 + am ** 2 / (Jr + msqrt(L_ ** 2 - am ** 2)) ** 2) ** mpf(-0.5) - 1); Dd = lambda Jr, L_: ES(Jr, L_) + MUm / (2 * (Jr + L_) ** 2)
y5o = np.mean([o['y'] for _, o, _ in ROWS['S3H']]); y5p = ROWS['S3H'][0][2]; y3o = np.mean([o['y'] for _, o, _ in ROWS['E3']]); y3p = ROWS['E3'][0][2]
for lab, y5, y3 in (('obs', y5o, y3o), ('model', y5p, y3p)):
    c5 = Dd(0, 3 + mpf(y5)) - Dd(0, 3); c3 = Dd(1 + mpf(y3), 2) - Dd(1, 2)
    pr(f"  {lab}: J 3D5/2 {y5:+.4e} -> {float(c5 * HA):+.4f} MHz; J 3D3/2 (L 2 stale) {y3:+.4e} -> {float(c3 * HA):+.4f} MHz; razem w rozszczepieniu {float((c5 - c3) * HA):+.4f} MHz")
pr('=== WERDYKTY ===')
for k in ('i', 'm', 'b', 'e'): pr(f"H1089{k}: {'TAK' if H[k] else 'NIE'}")
