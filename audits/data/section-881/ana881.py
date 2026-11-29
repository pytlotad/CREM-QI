# Audit 881: constant-power drag on the locked n = 2 state -- verdicts H881c, k, b, f, s, n + report -> out/ana881.txt.
# Written after prereg881.txt and the launch, before any result.
import os, glob, math, re, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
PQM = {'H': 5.6797e-9, 'Ps': 1.4215e-9}; TFREE = {'H': 1.7108e7, 'Ps': 3.4198e7}
def load(p):
    hdr = {}; rows = []; stop = False; ex = {}
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# 881'): t = ln.split()[2:]; ex = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# STOP'): stop = True
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    return hdr, ex, (np.array(rows) if rows else np.zeros((0, 15))), stop
def summ(p):
    name = os.path.basename(p)[:-4]; h, ex, q, stop = load(p); sp = 'H' if h['M1'] > 2 else 'Ps'
    ch = {(-0.5, 0.5): 'F0', (0.5, 0.5): 'F1'}[(h['MS1'], h['MS2'])]
    if sp == 'Ps': ch = {'F0': 'p-Ps', 'F1': 'o-Ps'}[ch]
    P, TD = ex['PFIX'], ex['TDRAG']; f = P / PQM[sp]
    Jp = q[:, 2] - (h['MS1'] * q[:, 7] + h['MS2'] * q[:, 8]) / (2 * math.pi); n = len(q); t = q[:, 1]
    pre = Jp[(t < TD) & (t > 0.8 * TD)]; Jpre = pre.mean() if len(pre) else float('nan')
    k0 = int(0.8 * n); Jk = Jp[k0:].mean(); dr = abs(Jp[int(0.9 * n):].mean() - Jp[int(0.7 * n):k0].mean())
    if stop or Jk < 0.9: cls = 'SPADEK'
    elif abs(Jk - 2) < 0.005 and dr < 0.002: cls = 'TRZYMA2'
    elif abs(Jk - 1) < 0.005 and dr < 0.002: cls = 'PRZEJSCIE'
    else: cls = 'W TOKU'
    i = np.where((t >= TD) & (Jp < 1.5))[0]; ttr = t[i[0]] - TD if len(i) else float('nan'); tfree = TFREE[sp] / f
    w = t >= TD; Wg, Wr = q[w, 13].sum(), q[w, 14].sum(); B = (Wg + Wr) / abs(Wr) if Wr else float('nan')
    return dict(name=name, sp=sp, ch=ch, f=f, P=P, TD=TD, Jpre=Jpre, Jk=Jk, dr=dr, cls=cls, ttr=ttr, tfree=tfree, B=B, Wg=Wg, Wr=Wr,
                rat=q[k0:, 4].mean() / q[0, 4], rmin=q[w, 9].min() if w.any() else float('nan'), stop=stop, tend=t[-1], q=q)
R = {os.path.basename(p)[:-4]: summ(p) for p in sorted(glob.glob(os.path.join(O, '*.txt'))) if not os.path.basename(p).startswith('C')}
pr("=== wszystkie biegi 881 ===")
for r in sorted(R.values(), key=lambda r: (r['sp'], r['ch'], r['f'])):
    pr(f"  {r['name']:16s} {r['sp']:2s} {r['ch']:5s} f {r['f']:7.0f} P {r['P']:.3e}  J_phi(przed) {r['Jpre']:.6f} J_k {r['Jk']:.6f} dryf {r['dr']:.1e}  {r['cls']:9s}"
       f" t_tr {r['ttr']:9.0f} t_free {r['tfree']:9.0f} t_tr/t_free {r['ttr'] / r['tfree']:6.3f}  B {r['B']:+.4f}  L_k/L0 {r['rat']:.3f} rmin {r['rmin']:.4f} t_k {r['tend']:.0f}{'  STOP' if r['stop'] else ''}")
cid = [l for l in open(os.path.join(D, 'out', 'runs881.log')) if l.startswith('C1') or l.startswith('C2')]
okc = len(cid) == 2 and all('IDENT' in l for l in cid); pr(f"H881c (kontrola bajtowa RR=0: {[l.strip() for l in cid]}): {'TAK' if okc else 'NIE'}")
k = R['K']; q = k['q']; t = q[:, 1]; i0 = np.argmin(np.abs(t - k['TD'])); rk = (q[-1, 6] - q[i0, 6]) / (-k['P'] * (t[-1] - t[i0]))
pr(f"H881k (kappa 0: dE / (-P dt) = {rk:.5f} w [0,99; 1,01]): {'TAK' if 0.99 <= rk <= 1.01 else 'NIE'}")
S = {x: r for x, r in R.items() if x.startswith('S_')}
CHS = ('F0', 'F1', 'p-Ps', 'o-Ps'); by = lambda ch, f: [r for r in S.values() if r['ch'] == ch and round(r['f']) == f][0]
okb = True
for ch in CHS:
    r = by(ch, 1); g = r['cls'] == 'TRZYMA2' and abs(r['B']) < 0.05; okb &= g; pr(f"  f 1 {ch:5s}: {r['cls']} J_k {r['Jk']:.6f} B {r['B']:+.4f} {'T' if g else 'N'}")
pr(f"H881b (GLOWNA; f 1: TRZYMA2 i |B| < 0,05 4/4): {'TAK' if okb else 'NIE'}")
okf = True; FS = (1, 10, 100, 300, 1000, 3000, 10000)
for ch in CHS:
    cl = [by(ch, f)['cls'] for f in FS]; fst = next((f for f, c in zip(FS, cl) if c != 'TRZYMA2'), None)
    g = cl[0] == 'TRZYMA2' and cl[-1] != 'TRZYMA2'; okf &= g; pr(f"  {ch:5s}: {list(zip(FS, cl))}  f* = {fst}  {'T' if g else 'N'}")
pr(f"H881f (prog w skanie, 4/4): {'TAK' if okf else 'NIE'}")
sel = [r for r in S.values() if r['ttr'] < 1.5e5 and r['tfree'] <= 7.5e4]; oks = len(sel) > 0
for r in sorted(sel, key=lambda r: (r['ch'], r['f'])):
    x = r['ttr'] / r['tfree']; g = 0.7 <= x <= 1.43; oks &= g; pr(f"  {r['name']:16s}: t_tr / t_free {x:.3f} {'T' if g else 'N'}")
pr(f"H881s (zejscie swobodne, {len(sel)} biegow): {'TAK' if oks else 'NIE'}")
okn = True
for ch in CHS:
    r = by(ch, 10000); okn &= r['cls'] == 'PRZEJSCIE'; pr(f"  f 10000 {ch:5s}: {r['cls']} J_k {r['Jk']:.6f}{'  STOP' if r['stop'] else ''}")
pr(f"H881n (f 10000: PRZEJSCIE 4/4): {'TAK' if okn else 'NIE'}")
pr("=== RAPORT: przesuniecie blokady n = 2 pod oporem (J_k - J_phi przed) i bilans pola ===")
for ch in CHS:
    for f in FS:
        r = by(ch, f)
        if r['cls'] == 'TRZYMA2': pr(f"  {ch:5s} f {f:6d}: dJ {r['Jk'] - r['Jpre']:+.3e}  B {r['B']:+.4f}  Wg {r['Wg']:.4e}  Wrr {r['Wr']:.4e}")
