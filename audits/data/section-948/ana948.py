# Audit 948: rules H948b, c, d, a, z, h + report (pre-registered in prereg948.txt).  Written after the start of the runs, before the results.
# Per run from the cycle rows: Lc (column L), J_tot, Jr, t.  Target T = nearest allowed l + 1/2 (n 1: 1/2; n 2: 1/2 or 3/2) to L_k (mean Lc of the last 20 %).
import os, math, tarfile, numpy as np
D948 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D948, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D948; __file__ = os.path.join(D, 'ana948.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
CH = {'P_Q_H_Z': 'Z', 'P_F_H_F0': 'F0', 'P_F_H_F1': 'F1', 'P_P_P_pPs': 'pPs', 'P_P_P_oPs': 'oPs'}; CHS = ('Z', 'F0', 'F1', 'pPs', 'oPs')
ALL = [l.split()[0] for l in open(os.path.join(D, 'out', 'runs948.log')) if l.split() and l.split()[0][:2] in ('X_', 'Z_', 'C_', 'K_')]
def raw(nm):
    p = os.path.join(O, nm + '.txt'); return open(p, 'rb').read() if os.path.exists(p) else None
def info(nm):
    t = nm.split('_'); arm = t[0]; ch = CH['_'.join(t[1:5])]; n = int(t[5][1:]); Ls = int(t[-1][1:]) / 100; return arm, ch, n, Ls
def run(nm):
    b = raw(nm)
    if b is None: return None
    lines = b.decode().splitlines(); st = [l for l in lines if l.startswith('# STOP')]
    h, c, _ = load(lines); arm, ch, n, Ls = info(nm); L = np.array(c['L']); t = np.array(c['t']); N = len(L)
    r = dict(nm=nm, arm=arm, ch=ch, n=n, Ls=Ls, st=st, N=N)
    if N < 30: r.update(short=True); return r
    i5 = 5; m = N - i5; p = L[i5:i5 + max(2, m // 5)]; k = L[N - max(2, m // 5):]
    Lk = k.mean(); allowed = (0.5,) if n == 1 else (0.5, 1.5); T = min(allowed, key=lambda a: abs(a - Lk)); Ts = min(allowed, key=lambda a: abs(a - Ls))
    Ap, Ak = (p.max() - p.min()) / 2, (k.max() - k.min()) / 2
    cap = abs(Lk - T) < 0.01 and (k.max() - k.min()) < 0.02
    near = np.where(np.abs(L - T) < 0.05)[0]; tn = t[near[0]] if len(near) else None
    sl = np.polyfit(t[N // 2:], L[N // 2:], 1)[0]; text = (T - L[-1]) / sl if sl != 0 and (T - L[-1]) / sl > 0 else None
    Jt = np.array(c['J_tot']); Jr = np.array(c['Jr']) if 'Jr' in c else None
    r.update(short=False, Lk=Lk, T=T, Ts=Ts, Ap=Ap, Ak=Ak, cap=cap, damp=(Ap > 0 and Ak / Ap < 0.5), tow=abs(Lk - T) < abs(Ls - T), tn=tn, sl=sl, text=text,
             J=Jt[N - max(2, m // 5):].mean() - n, Jr=Jr[N - max(2, m // 5):].mean() if Jr is not None else None, tend=t[-1])
    return r
R = {nm: run(nm) for nm in ALL}
pr("=== H948b: K (Z 1S q 10 k 1) = archiwum 923 bajtowo ===")
A = None
with tarfile.open(os.path.join(D, '..', 'section-923', 'runs', 'runs923_1.tar.xz'), 'r|xz') as tf:
    for mm in tf:
        if os.path.basename(mm.name) == 'P_Q_H_Z_n1_L1_q10_k10.txt': A = tf.extractfile(mm).read(); break
if A is None:
    with tarfile.open(os.path.join(D, '..', 'section-923', 'runs', 'runs923_2.tar.xz'), 'r|xz') as tf:
        for mm in tf:
            if os.path.basename(mm.name) == 'P_Q_H_Z_n1_L1_q10_k10.txt': A = tf.extractfile(mm).read(); break
okb = raw('K_P_Q_H_Z_n1_L1_q10_k10') is not None and raw('K_P_Q_H_Z_n1_L1_q10_k10') == A
pr(f"  K: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H948b: {'TAK' if okb else 'NIE'} ({int(okb)} / 1)")
pr("=== per bieg: L_s -> L_k (cel T), amplituda A_p -> A_k, wychwyt, J_tot - n, J_r, czas dojscia |Lc - T| < 0,05, dryf ===")
for nm in ALL:
    r = R[nm]
    if r is None: pr(f"  {nm}: brak"); continue
    if r['short']: pr(f"  {nm}: za malo cykli ({r['N']}) {r['st']}"); continue
    pr(f"  {nm}: L_s {r['Ls']:.2f} -> L_k {r['Lk']:.5f} (T {r['T']}, start blizej {r['Ts']}) | A {r['Ap']:.4f} -> {r['Ak']:.4f} | wychwyt {'T' if r['cap'] else 'N'} | ku celowi {'T' if r['tow'] else 'N'}"
       f" | J - n {r['J']:+.2e} J_r {r['Jr'] if r['Jr'] is None else format(r['Jr'], '.5f')} | t(|Lc - T| < 0,05) {r['tn'] if r['tn'] is None else format(r['tn'], '.0f')}"
       f" | dryf {r['sl']:+.2e} / j.a.{'' if r['text'] is None else f' (dojscie ~{r['text']:.2e})'} | cykle {r['N']} t_k {r['tend']:.0f}" + (f" | {r['st']}" if r['st'] else ''))
X = [R[nm] for nm in ALL if nm.startswith('X_')]
def frac(key, ch):
    rs = [r for r in X if r is not None and r['ch'] == ch]; ok = [r for r in rs if not r['short'] and r[key]]; return len(ok), len(rs)
pr("=== H948c (GLOWNA C): wychwyt w >= 90 % biegow X kazdego kanalu ===")
okc = {ch: frac('cap', ch)[1] > 0 and frac('cap', ch)[0] >= 0.9 * frac('cap', ch)[1] for ch in CHS}
pr('  ' + ', '.join(f"{ch} {frac('cap', ch)[0]} / {frac('cap', ch)[1]}" for ch in CHS)); pr(f"H948c (GLOWNA C): " + ', '.join(f"{ch} {'T' if okc[ch] else 'N'}" for ch in CHS) + f" -> {'TAK' if all(okc.values()) else 'NIE'}")
pr("=== H948d: tlumienie A_k / A_p < 0,5 w >= 90 % biegow X ===")
okd = {ch: frac('damp', ch)[1] > 0 and frac('damp', ch)[0] >= 0.9 * frac('damp', ch)[1] for ch in CHS}
pr('  ' + ', '.join(f"{ch} {frac('damp', ch)[0]} / {frac('damp', ch)[1]}" for ch in CHS)); pr(f"H948d: " + ', '.join(f"{ch} {'T' if okd[ch] else 'N'}" for ch in CHS) + f" -> {'TAK' if all(okd.values()) else 'NIE'}")
pr("=== raport: ruch ku celowi (|L_k - T| < |L_s - T|) ===")
pr('  ' + ', '.join(f"{ch} {frac('tow', ch)[0]} / {frac('tow', ch)[1]}" for ch in CHS))
pr("=== H948a: w biegach z wychwytem cel = najblizszy startu (n 2 L_s 1,0: raport) ===")
ca = [r for r in X if r is not None and not r['short'] and r['cap']]; bad = [r['nm'] for r in ca if r['Ls'] != 1.0 and r['T'] != r['Ts']]
pr(f"  wychwyty {len(ca)}; cel inny niz najblizszy: {bad if bad else 0}; L_s 1,0 -> " + ', '.join(f"{r['ch']} {r['T']}" for r in ca if r['Ls'] == 1.0))
pr(f"H948a: {'TAK' if ca and not bad else ('brak wychwytow' if not ca else 'NIE')}")
pr("=== H948z: kontrola Z (KAPR 0) |L_k - L_s| < 0,01 ===")
ZN = [nm for nm in ALL if nm.startswith('Z_')]; okz = bool(ZN) and all(R[nm] is not None and not R[nm]['short'] and abs(R[nm]['Lk'] - R[nm]['Ls']) < 0.01 for nm in ZN)
for nm in ZN: r = R[nm]; pr(f"  {nm}: " + ('brak / krotki' if r is None or r['short'] else f"L_s {r['Ls']:.2f} L_k {r['Lk']:.5f} |dL| {abs(r['Lk'] - r['Ls']):.5f}"))
pr(f"H948z: {'TAK' if okz else 'NIE'}")
pr("=== H948h: 0 STOP w 36 / 36 ===")
ns = [nm for nm in ALL if R[nm] is None or R[nm]['st']]; pr(f"  biegi {len(ALL)} | STOP / brak: {ns if ns else 0}"); pr(f"H948h: {'TAK' if ALL and not ns else 'NIE'}")
