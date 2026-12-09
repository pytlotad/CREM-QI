# Audit 950: rules H950b, n, p, c, h + report (pre-registered in prereg950.txt).  Written after the start of the runs, before the results.
# Drift s = slope of Lc(t) (column L of the cycle rows, first 5 cycles dropped) for t <= 3e4; H 0.005 and starts 0.4 / 0.7 / 1.3 from the 949 archive.
import os, math, tarfile, numpy as np
D950 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D950, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D950; __file__ = os.path.join(D, 'ana950.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
CH = {'P_Q_H_Z': 'Z', 'P_F_H_F0': 'F0', 'P_F_H_F1': 'F1', 'P_P_P_pPs': 'pPs', 'P_P_P_oPs': 'oPs'}; PRE = {v: k for k, v in CH.items()}; CHS = ('Z', 'F0', 'F1', 'pPs', 'oPs')
LOG = os.path.join(D, 'out', 'runs950.log')
ALL = [l.split()[0] for l in open(LOG) if len(l.split()) > 5 and l.split()[0].split('_')[0] in ('H2', 'H4', 'P', 'M', 'K')] if os.path.exists(LOG) else []
A949 = {}
with tarfile.open(os.path.join(D, '..', 'section-949', 'runs', 'runs949.tar.xz'), 'r|xz') as tf:
    for m in tf:
        b = os.path.basename(m.name)
        if b.endswith('.txt') and b.startswith('Z_'): A949[b[:-4]] = tf.extractfile(m).read()
def nm_of(arm, ch, n, Ls): return f"{arm}_{PRE[ch]}_n{n}_L1_q100_k{'10' if n == 1 else '40'}_s{round(100 * Ls):03d}"
def raw(nm):
    if nm.startswith('Z_'): return A949.get(nm)
    p = os.path.join(O, nm + '.txt'); return open(p, 'rb').read() if os.path.exists(p) else None
def run(nm):
    b = raw(nm)
    if b is None: return None
    lines = b.decode().splitlines(); st = [l for l in lines if l.startswith('# STOP')]
    h, c, _ = load(lines); L = np.array(c['L']); t = np.array(c['t']); N = len(L); n = int(nm.split('_')[5][1:])
    r = dict(nm=nm, st=st, N=N, n=n)
    if N < 30: r.update(short=True); return r
    w = (np.arange(N) >= 5) & (t <= 3e4); s = np.polyfit(t[w], L[w], 1)[0] if w.sum() > 5 else None
    sa = np.polyfit(t[5:], L[5:], 1)[0]; k = max(2, (N - 5) // 5)
    r.update(short=False, s=s, sa=sa, Lk=L[N - k:].mean(), J=np.array(c['J_tot'])[N - k:].mean() - n, tend=t[-1])
    return r
f = lambda x, s: 'brak' if x is None else format(x, s)
R = {nm: run(nm) for nm in ALL}
for ch in CHS:
    for n, Ls in ((1, 0.4), (2, 0.7), (2, 1.3)): z = nm_of('Z', ch, n, Ls); R[z] = run(z)
ok = lambda r: r is not None and not r['short'] and r['s'] is not None
pr("=== H950b: K = kontrola 949 Z wodor n 1 0,4 bajtowo ===")
kb = raw('K_P_Q_H_Z_n1_L1_q100_k10_s040'); okb = kb is not None and kb == A949.get('Z_P_Q_H_Z_n1_L1_q100_k10_s040')
pr(f"  K: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H950b: {'TAK' if okb else 'NIE'} ({int(okb)} / 1)")
pr("=== per bieg: s (t <= 3e4), s caly bieg, L_k, J - n, t_k ===")
for nm in sorted(R):
    r = R[nm]
    if r is None: pr(f"  {nm}: brak"); continue
    if r['short']: pr(f"  {nm}: za malo cykli ({r['N']}) {r['st']}"); continue
    pr(f"  {nm}: s {f(r['s'], '+.3e')} | s caly {r['sa']:+.3e} | L_k {r['Lk']:.5f} | J - n {r['J']:+.2e} | t_k {r['tend']:.0f}" + (f" | {r['st']}" if r['st'] else ''))
SER = ((1, 0.4), (2, 0.7))
pr("=== H950n: |s(H/2) - s(H)|, |s(H/4) - s(H)| < 0,1 |s(H)| ===")
okn = {}
for ch in CHS:
    okn[ch] = True
    for n, Ls in SER:
        a, b2, b4 = (R.get(nm_of(x, ch, n, Ls)) for x in ('Z', 'H2', 'H4'))
        if not (ok(a) and ok(b2) and ok(b4)): okn[ch] = False; pr(f"  {ch} n {n} {Ls}: brak"); continue
        d2, d4 = abs(b2['s'] - a['s']) / abs(a['s']), abs(b4['s'] - a['s']) / abs(a['s']); g = d2 < 0.1 and d4 < 0.1; okn[ch] &= g
        pr(f"  {ch} n {n} {Ls}: s H / H2 / H4 {a['s']:+.3e} / {b2['s']:+.3e} / {b4['s']:+.3e} | wzgl. {d2:.3f} / {d4:.3f} {'T' if g else 'N'}")
pr(f"H950n: " + ', '.join(f"{c} {'T' if okn[c] else 'N'}" for c in CHS) + f" -> {'TAK' if all(okn.values()) else 'NIE'}")
pr("=== H950p (GLOWNA P): |s(KAPPA 0)| < 0,05 |s(H)| ===")
okp = {}
for ch in CHS:
    okp[ch] = True
    for n, Ls in SER:
        a, p = R.get(nm_of('Z', ch, n, Ls)), R.get(nm_of('P', ch, n, Ls))
        if not (ok(a) and ok(p)): okp[ch] = False; pr(f"  {ch} n {n} {Ls}: brak"); continue
        x = abs(p['s']) / abs(a['s']); g = x < 0.05; okp[ch] &= g
        pr(f"  {ch} n {n} {Ls}: s(H) {a['s']:+.3e} s(KAPPA 0) {p['s']:+.3e} | stosunek {x:.4f} {'T' if g else 'N'} | P: J - n {p['J']:+.2e} L_k {p['Lk']:.5f}")
pr(f"H950p (GLOWNA P): " + ', '.join(f"{c} {'T' if okp[c] else 'N'}" for c in CHS) + f" -> {'TAK' if all(okp.values()) else 'NIE'}")
pr("=== H950c: przy celu |s| < 1e-8 / j.a. (n 1 0,5; n 2 0,5 / 1,5) ===")
okc = {}
for ch in CHS:
    rs = [R.get(nm_of('M', ch, n, Ls)) for n, Ls in ((1, 0.5), (2, 0.5), (2, 1.5))]
    okc[ch] = all(ok(r) and abs(r['s']) < 1e-8 for r in rs)
    pr(f"  {ch}: " + ', '.join(f(None if not ok(r) else r['s'], '+.3e') for r in rs) + f" {'T' if okc[ch] else 'N'}")
pr(f"H950c: " + ', '.join(f"{c} {'T' if okc[c] else 'N'}" for c in CHS) + f" -> {'TAK' if all(okc.values()) else 'NIE'}")
pr("=== raport: mapa dryfu s(L_s) (t <= 3e4; + = L rosnie), znak wobec celu ===")
MAP = ((1, 0.4, 'Z'), (1, 0.5, 'M'), (1, 0.6, 'M'), (2, 0.5, 'M'), (2, 0.7, 'Z'), (2, 1.0, 'M'), (2, 1.3, 'Z'), (2, 1.5, 'M'), (2, 1.7, 'M'))
for ch in CHS:
    pr(f"  {ch}: " + ' | '.join(f"n {n} {Ls}: {f(None if not ok(R.get(nm_of(a, ch, n, Ls))) else R[nm_of(a, ch, n, Ls)]['s'], '+.2e')}" for n, Ls, a in MAP))
pr("=== H950h: 0 STOP w 61 / 61 ===")
bad = [nm for nm in ALL if R[nm] is None or R[nm]['short'] or R[nm]['st']]
pr(f"  biegi {len(ALL)} | STOP / brak / krotkie: {len(bad)} {bad if bad else ''}"); pr(f"H950h: {'TAK' if len(ALL) == 61 and not bad else 'NIE'}")
