# Audit 925: rules H925b, h, t, g, c + report (pre-registered in prereg925.txt).  Written before the results; structure as ana924.py.
# Measures over the last 20 % of cycles: y = J_p - n, p = precession / 2 pi per cycle, thps; linear k -> 0 limits y0, p0, thps0 (hydrogen);
# R = y0 / p0, g = -thps0 GAM / p0, c = y0 / |thps0|; reference 923 from the 923 P runs (1S, q 10) in ../section-923/runs/runs923_{1,2}.tar.xz.
import os, sys, math, tarfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = sys.argv[1] if len(sys.argv) > 1 else os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True); TW = 2 * math.pi
CH = {'H': ('Z', 'F0', 'F1'), 'P': ('pPs', 'oPs')}; ARM = {'Z': 'Q', 'F0': 'F', 'F1': 'F', 'pPs': 'P', 'oPs': 'P'}
KT = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)); ARMS = ('G05', 'G20')
nm = lambda sp, ch, kt: f"P_{ARM[ch]}_{sp}_{ch}_n1_L1_q10_{kt}"
def load(lines):
    hdr = {}; rows = []; cols = None; stop = None
    for ln in lines:
        if isinstance(ln, bytes): ln = ln.decode()
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif ln.startswith('# STOP'): stop = ln.strip()[2:]
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows) if rows else np.zeros((0, len(cols))); return hdr, {c: q[:, i] for i, c in enumerate(cols)}, stop
def info(lines):
    h, c, st = load(lines); k = len(c['t'])
    if k < 10: return dict(st=st or 'za malo cykli', short=True)
    i0 = int(0.8 * k); t = lambda x: x[i0:].mean(); spin = (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / TW; p = c['dtheta-2pi'] / TW
    return dict(st=st, short=False, y=t(c['J_tot'] - spin) - 1, p=t(p), L=t(c['L']) - 0.5, Jr=t(c['Jr']) - 0.5, thps=t(c['thps']), thch=t(c['thch']),
                ncyc=k, GAM=h['GAM'], KAPPA=h['KAPPA'])
WANT = {nm(sp, ch, kt) for sp in CH for ch in CH[sp] for kt, _ in KT}; ARC = {}
for part in ('runs923_1.tar.xz', 'runs923_2.tar.xz'):
    with tarfile.open(os.path.join(D, '..', 'section-923', 'runs', part), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)[:-4]
            if b in WANT and m.name.endswith('.txt'): ARC[b] = tf.extractfile(m).read()
pr("=== H925b: K (linie P 923 1S q 10 k 1, RCOR 1) = archiwum 923 bajtowo ===")
nb = 0
for sp in CH:
    for ch in CH[sp]:
        b = nm(sp, ch, 'k10'); p = os.path.join(O, f"K_{b}.txt"); g = os.path.exists(p) and b in ARC and open(p, 'rb').read() == ARC[b]; nb += g
        pr(f"  K_{b}: {'IDENT' if g else 'ROZNE / brak'}")
pr(f"H925b: {'TAK' if nb == 5 else 'NIE'} ({nb} / 5)")
RI = {('923', sp, ch, kt): info(ARC[nm(sp, ch, kt)].decode().splitlines()) for sp in CH for ch in CH[sp] for kt, _ in KT}
for a in ARMS:
    for sp in CH:
        for ch in CH[sp]:
            for kt, _ in KT:
                p = os.path.join(O, f"{a}_{nm(sp, ch, kt)}.txt")
                if os.path.exists(p): RI[(a, sp, ch, kt)] = info(open(p))
pr("=== per bieg (srednie ostatnich 20 % cykli): y = J_p - n, p, y / p, thps, -thps GAM / p, L - 1/2, Jr - 1/2 ===")
ORD = ('923',) + ARMS; CHS = CH['H'] + CH['P']
for (a, sp, ch, kt), r in sorted(RI.items(), key=lambda z: ORD.index(z[0][0]) * 100 + list(CH).index(z[0][1]) * 10 + CHS.index(z[0][2]) + [x for x, _ in KT].index(z[0][3]) * 0.1):
    if r['short']: pr(f"  {a:4s} {sp} {ch:3s} {kt}: {r['st']}"); continue
    pr(f"  {a:4s} {sp} {ch:3s} {kt}: GAM {r['GAM']:.1e} KAPPA {r['KAPPA']:+.4e} | y {r['y']:+.3e} p {r['p']:+.3e} y/p {r['y'] / r['p']:+.4f} | thps {r['thps']:+.4f}"
       f" g {-r['thps'] * r['GAM'] / r['p']:+.4f} | L {r['L']:+.2e} Jr {r['Jr']:+.2e} | thch {r['thch']:+.4f} | cykle {r['ncyc']}" + (f" | {r['st']}" if r['st'] else ''))
def lim(a, sp, ch, key):
    rs = [RI.get((a, sp, ch, kt)) for kt, _ in KT]
    if any(r is None or r['short'] for r in rs): return None
    return np.polyfit([k for _, k in KT], [r[key] for r in rs], 1)[1]
pr("=== granice k -> 0 (wodor): y0, p0, thps0; R = y0 / p0, g = -thps0 GAM / p0, c = y0 / |thps0| ===")
M = {}
for a in ORD:
    for ch in CH['H']:
        y0, p0, t0 = lim(a, 'H', ch, 'y'), lim(a, 'H', ch, 'p'), lim(a, 'H', ch, 'thps')
        if y0 is None: M[(a, ch)] = None; pr(f"  {a:4s} H {ch:3s}: brak"); continue
        G = RI[(a, 'H', ch, 'k10')]['GAM']; M[(a, ch)] = dict(R=y0 / p0, g=-t0 * G / p0, c=y0 / abs(t0))
        pr(f"  {a:4s} H {ch:3s}: y0 {y0:+.3e} p0 {p0:+.3e} thps0 {t0:+.4f} | R {y0 / p0:+.4f} g {-t0 * G / p0:+.4f} c {y0 / abs(t0):.4e}"
           f" | L0 {lim(a, 'H', ch, 'L'):+.2e} Jr0 {lim(a, 'H', ch, 'Jr'):+.2e}")
def rule(lab, test):
    ok = {}
    for ch in CH['H']:
        try: ok[ch] = bool(test(ch))
        except TypeError: ok[ch] = False
    pr(f"{lab}: " + ', '.join(f"{c} {'T' if ok[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(ok.values()) else 'NIE'}")
pr("=== H925h: 0 STOP we wszystkich biegach; |J_p - n| <= 1e-3 w biegach wodoru ===")
okh = {}
for a in ARMS:
    bad = [(sp, ch, kt) for (aa, sp, ch, kt), r in RI.items() if aa == a and (r['short'] or r['st'] or (sp == 'H' and abs(r['y']) > 1e-3))]
    n = sum(1 for k in RI if k[0] == a); okh[a] = not bad and n == 15
    pr(f"  {a:4s}: {n} biegow, zle {len(bad)} {bad if bad else ''} -> {'T' if okh[a] else 'N'}")
pr(f"H925h: {'TAK' if all(okh.values()) else 'NIE'} (" + ', '.join(f"{a} {'T' if okh[a] else 'N'}" for a in ARMS) + ")")
v = lambda a, ch, key: M[(a, ch)][key]
pr("=== H925t: g_G05 i g_G20 w [0,85; 1,15] ===")
for ch in CH['H']: pr(f"  {ch:3s}: g_923 {M[('923', ch)]['g']:+.4f} g_G05 {M[('G05', ch)] and M[('G05', ch)]['g']} g_G20 {M[('G20', ch)] and M[('G20', ch)]['g']}")
rule('H925t', lambda ch: all(0.85 <= v(a, ch, 'g') <= 1.15 for a in ARMS))
pr("=== H925g (GLOWNA G): R_G05 / R_G20 >= 2,5 oraz R_G05 > R_923 > R_G20 ===")
for ch in CH['H']: pr(f"  {ch:3s}: R_G05 {M[('G05', ch)] and M[('G05', ch)]['R']} R_923 {M[('923', ch)]['R']:+.4f} R_G20 {M[('G20', ch)] and M[('G20', ch)]['R']}"
                      + (f" R_G05 / R_G20 {v('G05', ch, 'R') / v('G20', ch, 'R'):+.3f}" if M[('G05', ch)] and M[('G20', ch)] else ''))
rule('H925g', lambda ch: v('G05', ch, 'R') / v('G20', ch, 'R') >= 2.5 and v('G05', ch, 'R') > v('923', ch, 'R') > v('G20', ch, 'R'))
pr("=== H925c (GLOWNA C): c_G05 / c_923 i c_G20 / c_923 w [0,85; 1,15] ===")
for ch in CH['H']: pr(f"  {ch:3s}: c_923 {M[('923', ch)]['c']:.4e}" + ''.join(f" c_{a} / c_923 {v(a, ch, 'c') / v('923', ch, 'c'):.4f}" for a in ARMS if M[(a, ch)]))
rule('H925c', lambda ch: all(0.85 <= v(a, ch, 'c') / v('923', ch, 'c') <= 1.15 for a in ARMS))
pr("=== RAPORT Ps 1S: y = a + b / k, p0 i thps0 liniowo; R_a = a / p0, g = -thps0 GAM / p0 ===")
for a in ORD:
    for ch in CH['P']:
        rs = [RI.get((a, 'P', ch, kt)) for kt, _ in KT]
        if any(r is None or r['short'] for r in rs): pr(f"  {a:4s} P {ch:3s}: brak"); continue
        A_ = np.vstack([np.ones(3), [1 / k for _, k in KT]]).T; (ca, cb), *_ = np.linalg.lstsq(A_, [r['y'] for r in rs], rcond=None)
        p0, t0 = lim(a, 'P', ch, 'p'), lim(a, 'P', ch, 'thps'); G = rs[1]['GAM']
        pr(f"  {a:4s} P {ch:3s}: a {ca:+.3e} b {cb:+.3e} p0 {p0:+.3e} R_a {ca / p0:+.4f} thps0 {t0:+.4f} g {-t0 * G / p0:+.4f} | L0 {lim(a, 'P', ch, 'L'):+.2e} Jr0 {lim(a, 'P', ch, 'Jr'):+.2e}")
