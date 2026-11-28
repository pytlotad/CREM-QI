# Audit 878: verdicts H878c, e, f, p, s, q, z + report -> out/ana878.txt.  Written after prereg878.txt and the launch, before any result.
import os, glob, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
MH = 1836.15267343; EH = 6579683920.502; CL = 299792458.0; HEV = 4.135667696e-15; D12 = (128 * math.sqrt(2) / 243) ** 2
def load(p):
    hdr = {}; cyc = []; dip = []; jt = None
    for ln in open(p):
        if ln.startswith('# 871'):
            t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# DIP'): dip.append([float(x) for x in ln.split()[2:]])
        elif ln.startswith('# JUMP'): jt = float(ln.split()[3])
        elif not ln.startswith('#') and ln.strip(): cyc.append([float(x) for x in ln.split()])
    return hdr, np.array(cyc), dip, jt
def prof(n, a, w, rho):
    u = np.linspace(0, 2 * np.pi, 2001)[:-1]
    return np.array([np.mean(np.exp(-(r * r + a * a - 2 * r * a * np.cos(u)) / (2 * w * w)) * np.cos(n * u)) for r in rho])
def Ipred(nlo, nhi, mu, w):
    alo, ahi = nlo ** 2 / mu, nhi ** 2 / mu; rho = np.linspace(0, ahi + 8 * w, 6001); dr = rho[1] - rho[0]
    g1, g2 = prof(nlo, alo, w, rho), prof(nhi, ahi, w, rho)
    G1 = g1 / np.sqrt(2 * np.pi * np.sum(g1 * g1 * rho) * dr); G2 = g2 / np.sqrt(2 * np.pi * np.sum(g2 * g2 * rho) * dr)
    return np.sum(rho ** 2 * G1 * G2) * dr
def fitamp(t, X, Y, oms, k=1):
    A = [np.ones_like(t)] + [f(o * t) for o in oms for f in (np.cos, np.sin)]; A = np.array(A).T
    cx = np.linalg.lstsq(A, X, rcond=None)[0]; cy = np.linalg.lstsq(A, Y, rcond=None)[0]
    return math.sqrt((cx[2 * k - 1] ** 2 + cx[2 * k] ** 2 + cy[2 * k - 1] ** 2 + cy[2 * k] ** 2) / 2)
def jumprun(p):
    nm = os.path.basename(p)[:-4]; hdr, cyc, dip, jt = load(p); m1 = hdr['M1']; mu = m1 / (m1 + 1); sp = 'H' if m1 > 2 else 'Ps'
    t = nm.split('_'); hi, lo = int(t[1][1]), int(t[1][2]); w = hdr['W']; Ehi, Elo = -mu / (2 * hi * hi), -mu / (2 * lo * lo)
    ob = abs(Ehi - Elo); Tn = lambda n: 2 * math.pi * n ** 3 / mu; tb = 2 * math.pi / ob; TJ = jt if jt is not None else 3000.0
    ta = TJ + 2 * hdr['TAUEX'] + 2 * Tn(lo); oms = [ob, 2 * math.pi / Tn(lo), 4 * math.pi / Tn(lo), 2 * math.pi / Tn(hi), 4 * math.pi / Tn(hi)]
    rows = [d for d in dip if d[0] >= ta]; tt = np.array([d[0] for d in rows]); X = np.array([d[1] for d in rows]); Y = np.array([d[2] for d in rows])
    def shares(d):
        if len(d) <= 5: return None
        ps = {}; 
        for i in range(5, len(d), 2): ps[d[i]] = d[i + 1]
        plo = sum(v for e, v in ps.items() if abs(e - Elo) < 1e-4); phi = sum(v for e, v in ps.items() if abs(e - Ehi) < 1e-4); return plo, phi
    sh = [shares(d) for d in rows]; subs = []; t0 = ta
    while t0 + 8 * tb <= tt[-1] + 1e-9:
        sel = (tt >= t0) & (tt < t0 + 8 * tb)
        if sel.sum() > 20:
            db = fitamp(tt[sel], X[sel], Y[sel], oms); s_ = [sh[i] for i in np.where(sel)[0]]
            pp = (float(np.mean([x[0] for x in s_])), float(np.mean([x[1] for x in s_]))) if s_[0] is not None else None
            subs.append(dict(t0=t0, db=db, p=pp, sel=sel))
        t0 += 8 * tb
    return dict(name=nm, sp=sp, hi=hi, lo=lo, w=w, mu=mu, ob=ob, oms=oms, tt=tt, X=X, Y=Y, subs=subs, I=Ipred(lo, hi, mu, w), asr=0.5 * (lo * lo + hi * hi) / mu)
J = {os.path.basename(p)[:-4]: jumprun(p) for p in sorted(glob.glob(os.path.join(O, '[BZ]_*.txt')))}
for k, r in J.items():   # Z: shares from the B twin (same times)
    if k.startswith('Z_'):
        tw = J['B_' + k[2:]]
        for s, st in zip(r['subs'], tw['subs']): s['p'] = st['p']; s['dbtw'] = st['db']
def qs(r):
    Q = []; Q0 = []
    for s in r['subs']:
        if s['p'] is None: continue
        g = math.sqrt(max(s['p'][0] * s['p'][1], 1e-300)); Q.append(s['db'] / (2 * math.pi * g * r['I']) if r['I'] > 0 else float('nan')); Q0.append(s['db'] / (g * r['asr']))
    return (float(np.median(Q)) if Q else float('nan')), (float(np.median(Q0)) if Q0 else float('nan'))
pr("=== biegi skoku (B, Z) ===")
for k, r in J.items():
    Q, Q0 = qs(r); pr(f"  {k:18s} {r['sp']:2s} {r['hi']}->{r['lo']} w {r['w']:.2f}  podokien {len(r['subs'])}  2 pi I {2 * math.pi * r['I']:.4e}  Q {Q:.4f}  Q0 {Q0:.4e}")
    for s in r['subs']:
        pr(f"      t0 {s['t0']:9.1f}  d_b {s['db']:.4e}  p_lo {s['p'][0] if s['p'] else float('nan'):.4f}  p_hi {s['p'][1] if s['p'] else float('nan'):.4f}")
lg = open(os.path.join(D, 'out', 'runs878.log')).read(); okc = 'C1 IDENT' in lg and 'C2 IDENT' in lg
pr(f"H878c (local878 = local877 bajt w bajt): {'TAK' if okc else 'NIE'}")
# H878e
def cycJ(p):
    if not os.path.exists(p): return None, False
    hdr, cyc, dip, jt = load(p); err = os.path.getsize(p[:-4] + '.err') > 0 if os.path.exists(p[:-4] + '.err') else False
    return (cyc[:, 2] if len(cyc) else np.zeros(0)), err
ge = 0
for tag in ('H1', 'H2', 'P1', 'P2', 'H1_F0', 'H1_F1', 'P1_pPs', 'P1_oPs'):
    a, ea = cycJ(os.path.join(O, f'EA_{tag}.txt')); b, eb = cycJ(os.path.join(O, f'EB_{tag}.txt')); n = int(tag[1])
    if a is None or b is None or len(a) < 10 or len(b) < 10: pr(f"  E {tag}: brak danych"); continue
    m = min(len(a), len(b)); dj = float(np.max(np.abs(a[:m] - b[:m])))
    la = abs(a[int(0.8 * len(a)):].mean() - n) < 0.005; lb = abs(b[int(0.8 * len(b)):].mean() - n) < 0.005
    g = dj < 1e-7 and la == lb and len(a) == len(b) and not eb; ge += g
    pr(f"  E {tag}: cykli A {len(a)} B {len(b)}{'  B BLAD (stderr)' if eb else ''}  max|dJ| {dj:.3e}  LOCK A {'T' if la else 'N'} B {'T' if lb else 'N'}  {'T' if g else 'N'}")
pr(f"H878e ({ge}/8): {'TAK' if ge == 8 else 'NIE'}")
# H878f
gf = 0; FR = {}
for k in ('B_H21_w1.5_F0', 'B_H21_w1.5_F1', 'B_P21_w1.5_pPs', 'B_P21_w1.5_oPs', 'B_H32_w1.5'):
    r = J[k]; s = max(r['subs'], key=lambda s: s['p'][0] * s['p'][1]); grid = np.linspace(0.8, 1.2, 401) * r['ob']
    amps = [fitamp(r['tt'][s['sel']], r['X'][s['sel']], r['Y'][s['sel']], [om] + r['oms'][1:]) for om in grid]; ws = grid[int(np.argmax(amps))]
    FR[k] = ws; g = abs(ws / r['ob'] - 1) < 0.01; gf += g; pr(f"  {k}: omega*/omega_b = {ws / r['ob']:.5f} {'T' if g else 'N'}")
pr(f"H878f ({gf}/5): {'TAK' if gf == 5 else 'NIE'}")
gp = 0; LP = ('B_H21_w1.0', 'B_H21_w1.5_F0', 'B_H21_w1.5_F1', 'B_H32_w1.0', 'B_H32_w1.5', 'B_P21_w1.5_pPs', 'B_P21_w1.5_oPs', 'B_P21_w2.0', 'B_P32_w2.0')
for k in LP:
    Q, _ = qs(J[k]); g = 0.5 <= Q <= 2; gp += g; pr(f"  {k}: Q {Q:.4f} {'T' if g else 'N'}")
pr(f"H878p (GLOWNA, {gp}/9): {'TAK' if gp == 9 else 'NIE'}")
gs = 0
for k in ('B_H21_w0.25', 'B_H32_w0.25', 'B_P21_w0.25', 'B_P32_w0.25'):
    _, Q0 = qs(J[k]); g = Q0 < 1e-6; gs += g; pr(f"  {k}: Q0 {Q0:.3e} {'T' if g else 'N'}")
pr(f"H878s ({gs}/4): {'TAK' if gs == 4 else 'NIE'}")
gq = 0
for k in ('B_H31_w1.5', 'B_P31_w1.5'):
    _, Q0 = qs(J[k]); g = Q0 < 1e-3; gq += g; pr(f"  {k}: Q0 {Q0:.3e} {'T' if g else 'N'}")
pr(f"H878q ({gq}/2): {'TAK' if gq == 2 else 'NIE'}")
gz = 0
for k in ('Z_H21_w1.5_F0', 'Z_P21_w1.5_pPs'):
    rr = [s['db'] / s['dbtw'] for s in J[k]['subs'] if s.get('dbtw')]; q = float(np.median(rr)); g = q < 0.05; gz += g; pr(f"  {k}: d_b(Z)/d_b(B) {q:.3e} {'T' if g else 'N'}")
pr(f"H878z ({gz}/2): {'TAK' if gz == 2 else 'NIE'}")
pr("=== RAPORT ===")
for k, ref in (('B_H21_w1.5_F0', 2466061413.187), ('B_P21_w1.5_pPs', 1233607216.4)):
    r = J[k]; f = r['ob'] * EH; fs = FR[k] * EH
    pr(f"  {k}: omega_b = {f:.1f} MHz = {CL / (f * 1e6) * 1e9:.4f} nm = {HEV * f * 1e6:.6f} eV (Bohr z mu; wobec 1S-2S {f / ref - 1:+.3e} = {HEV * (f - ref) * 1e12:+.1f} ueV); "
       f"skan omega* = {fs:.4e} MHz")
for k in ('B_H21_w1.0', 'B_H21_w1.5_F0', 'B_H21_w1.5_F1'):
    r = J[k]; Q, _ = qs(r); pr(f"  {k}: A_model/A_QM z rachunku {(math.pi * r['I']) ** 2 / (2 * D12):.4e}, ze zmierzonego Q {(Q * math.pi * r['I']) ** 2 / (2 * D12):.4e}")
