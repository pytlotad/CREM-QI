# Audit 926: rules H926k, l, f, r, g, s, t + report (pre-registered in prereg926.txt, criterion per POPRAWKA 1).  Written before the results.
# Arm F: engine runs out/runs/F_*.txt (free orbit, KAPPA = KAPR = 0): y_def = (J_tot - spin) - Jr - L, p (last 20 % of cycles).
# Arm Q: out/coh926.txt (coh926.py).  Measured references from prereg926.txt; 2S R_meas from the 923 P runs 2S q 10 k 2 / 4 / 8 (runs923_2.tar.xz).
import os, sys, math, re, tarfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = sys.argv[1] if len(sys.argv) > 1 else os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True); TW = 2 * math.pi
CH = {'H': ('Z', 'F0', 'F1'), 'P': ('pPs', 'oPs')}; ARM = {'Z': 'Q', 'F0': 'F', 'F1': 'F', 'pPs': 'P', 'oPs': 'P'}
def load(lines):
    hdr = {}; rows = []; cols = None; stop = None
    for ln in lines:
        if isinstance(ln, bytes): ln = ln.decode()
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif ln.startswith('# STOP'): stop = ln.strip()[2:]
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows) if rows else np.zeros((0, len(cols))); return hdr, {c: q[:, i] for i, c in enumerate(cols)}, stop
def info(lines, n):
    h, c, st = load(lines); k = len(c['t'])
    if k < 10: return dict(st=st or 'za malo cykli', short=True)
    i0 = int(0.8 * k); t = lambda x: x[i0:].mean(); sd = lambda x: x[i0:].std(); spin = (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / TW; p = c['dtheta-2pi'] / TW
    yd = c['J_tot'] - spin - c['Jr'] - c['L']
    return dict(st=st, short=False, yd=t(yd), ydsd=sd(yd), p=t(p), y=t(c['J_tot'] - spin) - n, L=t(c['L']), Jr=t(c['Jr']), ncyc=k,
                dr=(c['J_tot'][-1] - c['J_tot'][i0]), E=t(c['E']))
# --- arm F
pr("=== RAMIE F (orbita swobodna, KAPPA = KAPR = 0): y_def = (J_tot - spin) - Jr - L, srednie ostatnich 20 % cykli ===")
F = {}
for n, kt in ((1, 'k10'), (2, 'k40')):
    for sp in CH:
        for ch in CH[sp]:
            b = f"F_P_{ARM[ch]}_{sp}_{ch}_n{n}_L1_q10_{kt}"; p = os.path.join(O, b + '.txt')
            if not os.path.exists(p): pr(f"  {b}: brak"); continue
            r = info(open(p), n); F[(n, sp, ch)] = r
            if r['short']: pr(f"  {b}: {r['st']}"); continue
            pr(f"  n{n} {sp} {ch:3s}: y_def {r['yd']:+.3e} (sd {r['ydsd']:.1e}) p {r['p']:+.3e} y_def / p {r['yd'] / r['p']:+.4f} | J_tot - spin - n {r['y']:+.3e} L {r['L']:.6f}"
               f" Jr {r['Jr']:.6f} | dryf J_tot w 20 % {r['dr']:+.1e} | cykle {r['ncyc']}" + (f" | {r['st']}" if r['st'] else ''))
okf = {}
for ch in CH['H']:
    v = [F.get((n, 'H', ch)) for n in (1, 2)]; okf[ch] = all(r is not None and not r['short'] and not r['st'] and abs(r['yd'] / r['p']) <= 0.05 for r in v)
pr("H926f: " + ', '.join(f"{c} {'T' if okf[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(okf.values()) else 'NIE'}")
# --- arm Q
Q = {}
for ln in open(os.path.join(D, 'out', 'coh926.txt')):
    m = re.match(r'(.{16}) \|', ln)
    if not m: continue
    lab = m.group(1).strip(); g = lambda k: float(re.search(k + r' ([+-]?[0-9.e+-]+)', ln).group(1))
    Q[lab] = dict(R=g('R_pred'), th=g('thps_pred'), Rmax=g('R_max'), rms=g('rms fazy'), edge='KRAWEDZ' in ln)
pr("=== RAMIE Q (coh926.py): R_pred = d_s / p - n (nachylenie fazy S_K), thps_pred; raport R_max (max |Z|) ===")
for k, v in Q.items(): pr(f"  {k:16s}: R_pred {v['R']:+.4f} thps_pred {v['th']:+.4f} | R_max {v['Rmax']:+.4f} rms fazy {v['rms']:.1e}" + (' KRAWEDZ' if v['edge'] else ''))
k1 = abs(Q['Q1 kolowa n1 W2']['R']) <= 0.02; k2 = abs(Q['Q2 1S W0.1']['R'] + 0.5) <= 0.05; okk = k1 and k2
pr(f"H926k: Q1 |R| {abs(Q['Q1 kolowa n1 W2']['R']):.4f} {'T' if k1 else 'N'}, Q2 |R + 1/2| {abs(Q['Q2 1S W0.1']['R'] + 0.5):.4f} {'T' if k2 else 'N'} -> {'TAK' if okk else 'NIE'}")
dl = abs(Q['Q4 1S W2 p2x']['R'] - Q['Q3 1S W2']['R']); pr(f"H926l: |R(p 2x) - R(p)| {dl:.4f} -> {'TAK' if dl <= 0.01 else 'NIE'}")
# measured references (prereg926.txt)
RM = {'Q3 1S W1.6': (0.1365, 0.1364, 0.1364), 'Q3 1S W2': (0.1499, 0.1499, 0.1499), 'Q3 1S W3': (0.1732, 0.1732, 0.1732),
      'Q5 1S W2 G05': (0.1604, 0.1603, 0.1603), 'Q5 1S W2 G20': (0.1557, 0.1556, 0.1556)}
TM = {'Q3 1S W1.6': -0.0931, 'Q3 1S W2': -0.1043, 'Q3 1S W3': -0.1173, 'Q5 1S W2 G05': -0.2016, 'Q5 1S W2 G20': -0.0537}
# 2S R_meas from the 923 archive
ARC = {}
with tarfile.open(os.path.join(D, '..', 'section-923', 'runs', 'runs923_2.tar.xz'), 'r|xz') as tf:
    for m in tf:
        b = os.path.basename(m.name)[:-4]
        if m.name.endswith('.txt') and '_H_' in b and '_n2_L1_q10_' in b: ARC[b] = tf.extractfile(m).read().decode().splitlines()
R2 = {}
for ch in CH['H']:
    rs = [info(ARC[f"P_{ARM[ch]}_H_{ch}_n2_L1_q10_{kt}"], 2) for kt in ('k20', 'k40', 'k80')]; ks = [2, 4, 8]
    y0 = np.polyfit(ks, [r['y'] for r in rs], 1)[1]; p0 = np.polyfit(ks, [r['p'] for r in rs], 1)[1]; R2[ch] = y0 / p0
    pr(f"  2S zmierzone {ch:3s} (923 q 10, k 2 / 4 / 8): " + ' '.join(f"y/p {r['y'] / r['p']:+.3f}" for r in rs) + f" | y0 {y0:+.3e} p0 {p0:+.3e} R_meas {R2[ch]:+.4f}")
def rule(lab, cases, ref, tol, show):
    ok = {}
    for i, ch in enumerate(CH['H']):
        ok[ch] = all(abs(Q[c]['R'] - ref(c, i, ch)) <= tol for c in cases)
        pr(f"  {ch:3s}: " + ' '.join(f"{c.split()[-1]}: pred {Q[c]['R']:+.4f} meas {ref(c, i, ch):+.4f} ({Q[c]['R'] - ref(c, i, ch):+.4f})" for c in cases))
    v = 'TAK' if all(ok.values()) else 'NIE'
    pr(f"{lab}: " + ', '.join(f"{c} {'T' if ok[c] else 'N'}" for c in CH['H']) + f" -> {v if okk else v + ' (bez werdyktu: H926k NIE)'}")
pr("=== H926r (GLOWNA R): |R_pred - R_meas| <= 0,03, 1S W 1,6 / 2 / 3 ===")
rule('H926r', ['Q3 1S W1.6', 'Q3 1S W2', 'Q3 1S W3'], lambda c, i, ch: RM[c][i], 0.03, True)
pr("=== H926g: |R_pred - R_meas| <= 0,03, GAM 5e-4 / 2e-3 ===")
rule('H926g', ['Q5 1S W2 G05', 'Q5 1S W2 G20'], lambda c, i, ch: RM[c][i], 0.03, True)
pr("=== H926s: |R_pred(2S) - R_meas(2S)| <= 0,2 ===")
rule('H926s', ['Q6 2S W2'], lambda c, i, ch: R2[ch], 0.2, True)
pr("=== H926t: thps_pred w +-20 % thps0 zmierzonego ===")
okt = True
for c, t in TM.items():
    o = abs(Q[c]['th'] - t) <= 0.2 * abs(t); okt &= o; pr(f"  {c:16s}: pred {Q[c]['th']:+.4f} meas {t:+.4f} ({Q[c]['th'] / t:.3f} x) {'T' if o else 'N'}")
pr(f"H926t: {'TAK' if okt else 'NIE'} (jednakowo Z / F=0 / F=1: faza zmierzona ta sama do 1e-4)" + ('' if okk else ' (bez werdyktu: H926k NIE)'))
pr("=== RAPORT: krzywa R_pred(W) 1S; Ps 1S W 4 ===")
for c in ('Q2 1S W0.1', 'R 1S W0.25', 'R 1S W0.5', 'R 1S W1', 'Q3 1S W1.6', 'Q3 1S W2', 'Q3 1S W3', 'R Ps 1S W4'):
    if c in Q: pr(f"  {c:16s}: R_pred {Q[c]['R']:+.4f} R_max {Q[c]['Rmax']:+.4f} thps_pred {Q[c]['th']:+.4f}")
