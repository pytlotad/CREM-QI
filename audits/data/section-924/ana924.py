# Audit 924: rules H924b, h, c, w, a, d + report (pre-registered in prereg924.txt).  Written before the results.
# Measures over the last 20 % of cycles as ana923 (y = J_p - n, p = precession / 2 pi per cycle); R = y0 / p0 with linear k -> 0 limits (hydrogen);
# reference R_923 from the 923 P runs (1S, q 10) in ../section-923/runs/runs923_{1,2}.tar.xz; Ps report with y = a + b / k.
import os, math, tarfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True); TW = 2 * math.pi
CH = {'H': ('Z', 'F0', 'F1'), 'P': ('pPs', 'oPs')}; ARM = {'Z': 'Q', 'F0': 'F', 'F1': 'F', 'pPs': 'P', 'oPs': 'P'}
KT = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)); ARMS = ('W16', 'W30', 'D', 'A', 'C')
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
                Nps=t(c['Nps']), Nch=t(c['Nch']), ncyc=k, W=h['W'], DX=h['DX'], C=h['C'])
# --- reference 923 and K archive
WANT = {nm(sp, ch, kt) for sp in CH for ch in CH[sp] for kt, _ in KT}; ARC = {}
for part in ('runs923_1.tar.xz', 'runs923_2.tar.xz'):
    with tarfile.open(os.path.join(D, '..', 'section-923', 'runs', part), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)[:-4]
            if b in WANT and m.name.endswith('.txt'): ARC[b] = tf.extractfile(m).read()
pr("=== H924b: K (linie P 923 1S q 10 k 1, RCOR 1) = archiwum 923 bajtowo ===")
nb = 0
for sp in CH:
    for ch in CH[sp]:
        b = nm(sp, ch, 'k10'); p = os.path.join(O, f"K_{b}.txt"); g = os.path.exists(p) and b in ARC and open(p, 'rb').read() == ARC[b]; nb += g
        pr(f"  K_{b}: {'IDENT' if g else 'ROZNE / brak'}")
pr(f"H924b: {'TAK' if nb == 5 else 'NIE'} ({nb} / 5)")
RI = {('923', sp, ch, kt): info(ARC[nm(sp, ch, kt)].decode().splitlines()) for sp in CH for ch in CH[sp] for kt, _ in KT}
for a in ARMS:
    for sp in CH:
        for ch in CH[sp]:
            for kt, _ in KT:
                p = os.path.join(O, f"{a}_{nm(sp, ch, kt)}.txt")
                if os.path.exists(p): RI[(a, sp, ch, kt)] = info(open(p))
pr("=== per bieg (srednie ostatnich 20 % cykli): y = J_p - n, p, y / p, L - 1/2, Jr - 1/2, thps, thch, Nps, Nch ===")
for (a, sp, ch, kt), r in sorted(RI.items(), key=lambda z: (('923',) + ARMS).index(z[0][0]) * 100 + list(CH).index(z[0][1]) * 10 + (CH['H'] + CH['P']).index(z[0][2])):
    if r['short']: pr(f"  {a:4s} {sp} {ch:3s} {kt}: {r['st']}"); continue
    pr(f"  {a:4s} {sp} {ch:3s} {kt}: W {r['W']:.2f} DX {r['DX']:.2f} C {r['C']:.0f} | y {r['y']:+.3e} p {r['p']:+.3e} y/p {r['y'] / r['p']:+.4f} | L {r['L']:+.2e} Jr {r['Jr']:+.2e}"
       f" | thps {r['thps']:+.4f} thch {r['thch']:+.4f} | Nps {r['Nps']:+.3e} Nch {r['Nch']:+.3e} | cykle {r['ncyc']}" + (f" | {r['st']}" if r['st'] else ''))
def lim(a, sp, ch, key):
    rs = [RI.get((a, sp, ch, kt)) for kt, _ in KT]
    if any(r is None or r['short'] for r in rs): return None
    return np.polyfit([k for _, k in KT], [r[key] for r in rs], 1)[1]
def Rlim(a, sp, ch):
    y0, p0 = lim(a, sp, ch, 'y'), lim(a, sp, ch, 'p'); return (None, y0, p0) if y0 is None or p0 == 0 else (y0 / p0, y0, p0)
pr("=== granice k -> 0 (wodor): y0, p0, R = y0 / p0; D: y / p przy k 1 ===")
R = {}
for a in ('923',) + ARMS:
    for ch in CH['H']:
        if a == 'D':
            r = RI.get(('D', 'H', ch, 'k10')); R[(a, ch)] = None if r is None or r['short'] else r['y'] / r['p']
            r9 = RI[('923', 'H', ch, 'k10')]; R[('923k', ch)] = r9['y'] / r9['p']
            pr(f"  D    H {ch:3s}: y/p (k 1) {R[(a, ch)] if R[(a, ch)] is None else format(R[(a, ch)], '+.4f')} (923 k 1 {R[('923k', ch)]:+.4f})"); continue
        Rv, y0, p0 = Rlim(a, 'H', ch); R[(a, ch)] = Rv
        pr(f"  {a:4s} H {ch:3s}: " + ('brak' if Rv is None else f"y0 {y0:+.3e} p0 {p0:+.3e} R {Rv:+.4f} | L0 {lim(a, 'H', ch, 'L'):+.2e} Jr0 {lim(a, 'H', ch, 'Jr'):+.2e} thps0 {lim(a, 'H', ch, 'thps'):+.4f}"))
def rule(lab, test):
    ok = {}
    for ch in CH['H']:
        try: ok[ch] = bool(test(ch))
        except TypeError: ok[ch] = False
    pr(f"{lab}: " + ', '.join(f"{c} {'T' if ok[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(ok.values()) else 'NIE'}")
pr("=== H924h: 0 STOP we wszystkich biegach; |J_p - n| <= 1e-3 w biegach wodoru (A: tylko STOP i J) ===")
okh = {}
for a in ARMS:
    bad = [(sp, ch, kt) for (aa, sp, ch, kt), r in RI.items() if aa == a and (r['short'] or r['st'] or (sp == 'H' and abs(r['y']) > 1e-3))]
    n = sum(1 for k in RI if k[0] == a); okh[a] = not bad and n == (5 if a == 'D' else 15)
    pr(f"  {a:4s}: {n} biegow, zle {len(bad)} {bad if bad else ''} -> {'T' if okh[a] else 'N'}")
pr(f"H924h: {'TAK' if all(okh.values()) else 'NIE'} (" + ', '.join(f"{a} {'T' if okh[a] else 'N'}" for a in ARMS) + ")")
pr("=== H924c (GLOWNA C): |R_C - R_923| <= 0,02 przy p_C / p_923 w [0,15; 0,4] ===")
for ch in CH['H']:
    _, _, pc = Rlim('C', 'H', ch); _, _, p9 = Rlim('923', 'H', ch)
    pr(f"  {ch:3s}: R_C {R[('C', ch)]} R_923 {R[('923', ch)]:+.4f} p_C / p_923 {pc / p9 if pc is not None else None}")
rule('H924c', lambda ch: abs(R[('C', ch)] - R[('923', ch)]) <= 0.02 and 0.15 <= Rlim('C', 'H', ch)[2] / Rlim('923', 'H', ch)[2] <= 0.4)
pr("=== H924w (GLOWNA W): R_W30 - R_W16 >= 0,05 ===")
for ch in CH['H']: pr(f"  {ch:3s}: R_W16 {R[('W16', ch)]} R_923 (W 2) {R[('923', ch)]:+.4f} R_W30 {R[('W30', ch)]}")
rule('H924w', lambda ch: R[('W30', ch)] - R[('W16', ch)] >= 0.05)
pr("=== H924a: |R_A - R_923| <= 0,03 ===")
for ch in CH['H']: pr(f"  {ch:3s}: R_A {R[('A', ch)]} R_923 {R[('923', ch)]:+.4f}")
rule('H924a', lambda ch: abs(R[('A', ch)] - R[('923', ch)]) <= 0.03)
pr("=== H924d: |R_D - R_923(k 1)| <= 0,02 ===")
rule('H924d', lambda ch: abs(R[('D', ch)] - R[('923k', ch)]) <= 0.02)
pr("=== RAPORT Ps 1S: y = a + b / k (a = czesc niezalezna od kappa), p0 liniowo; R_a = a / p0 ===")
for a in ('923',) + ARMS:
    for ch in CH['P']:
        rs = [RI.get((a, 'P', ch, kt)) for kt, _ in KT]
        if a == 'D':
            r = rs[1]; pr(f"  {a:4s} P {ch:3s}: " + ('brak' if r is None or r['short'] else f"k 1: y {r['y']:+.3e} p {r['p']:+.3e}")); continue
        if any(r is None or r['short'] for r in rs): pr(f"  {a:4s} P {ch:3s}: brak"); continue
        A_ = np.vstack([np.ones(3), [1 / k for _, k in KT]]).T; (ca, cb), *_ = np.linalg.lstsq(A_, [r['y'] for r in rs], rcond=None); p0 = lim(a, 'P', ch, 'p')
        pr(f"  {a:4s} P {ch:3s}: a {ca:+.3e} b {cb:+.3e} p0 {p0:+.3e} R_a {ca / p0:+.4f} | L0 {lim(a, 'P', ch, 'L'):+.2e} Jr0 {lim(a, 'P', ch, 'Jr'):+.2e}")
