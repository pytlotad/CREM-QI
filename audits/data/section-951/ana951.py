# Audit 951: rules H951b, d, j, x, s, a, h + report (pre-registered in prereg951.txt).  Written after the start of the runs, before the results.
# D: drift s (slope of Lc for t <= 3e4, first 5 cycles dropped, as 950); X: capture as 948; G: L3 limits as 945 (ana911 meas / serq / lim), 923 archive for comparison.
import os, math, tarfile, numpy as np
D951 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D951, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D951; __file__ = os.path.join(D, 'ana951.py')
_load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs')); UEV = lambda x: x * HA_EV * 1e6
CH = {'P_Q_H_Z': 'Z', 'P_F_H_F0': 'F0', 'P_F_H_F1': 'F1', 'P_P_P_pPs': 'pPs', 'P_P_P_oPs': 'oPs'}; PRE = {v: k for k, v in CH.items()}; CHS = ('Z', 'F0', 'F1', 'pPs', 'oPs')
LOG = os.path.join(D, 'out', 'runs951.log')
ALL = [l.split()[0] for l in open(LOG) if len(l.split()) > 5 and l.split()[0].split('_')[0] in ('D', 'X', 'G', 'K')] if os.path.exists(LOG) else []
A923 = {}
for part in ('runs923_1.tar.xz', 'runs923_2.tar.xz'):
    with tarfile.open(os.path.join(D, '..', 'section-923', 'runs', part), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if b.endswith('.txt') and b.startswith('P_'): A923[b[:-4]] = tf.extractfile(m).read()
def raw(nm):
    p = os.path.join(O, nm + '.txt'); return open(p, 'rb').read() if os.path.exists(p) else None
f = lambda x, s: 'brak' if x is None else format(x, s)
def nm_of(arm, ch, n, Ls): return f"{arm}_{PRE[ch]}_n{n}_L1_q100_k{'10' if n == 1 else '40'}_s{round(100 * Ls):03d}"
def run(nm):
    b = raw(nm)
    if b is None: return None
    lines = b.decode().splitlines(); st = [l for l in lines if l.startswith('# STOP')]
    h, c, _ = load(lines); L = np.array(c['L']); t = np.array(c['t']); N = len(L); n = int(nm.split('_')[5][1:]); Ls = int(nm.split('_')[-1][1:]) / 100
    r = dict(nm=nm, st=st, N=N, n=n, Ls=Ls, ch=CH['_'.join(nm.split('_')[1:5])])
    if N < 30: r.update(short=True); return r
    w = (np.arange(N) >= 5) & (t <= 3e4); s = np.polyfit(t[w], L[w], 1)[0] if w.sum() > 5 else None
    k = max(2, (N - 5) // 5); kk = L[N - k:]; Lk = kk.mean(); allowed = (0.5,) if n == 1 else (0.5, 1.5); T = min(allowed, key=lambda a: abs(a - Lk))
    near = np.where(np.abs(L - T) < 0.05)[0]
    r.update(short=False, s=s, Lk=Lk, T=T, cap=abs(Lk - T) < 0.01 and (kk.max() - kk.min()) < 0.02, t05=t[near[0]] if len(near) else None,
             J=np.array(c['J_tot'])[N - k:].mean() - n, tend=t[-1])
    return r
R = {nm: run(nm) for nm in ALL if nm[0] in 'DX'}
ok = lambda r: r is not None and not r['short']
pr("=== H951b: K (linia 923 Z 1S q 10 k 1, PSIP 0) = archiwum 923 bajtowo ===")
kb = raw('K_P_Q_H_Z_n1_L1_q10_k10'); okb = kb is not None and kb == A923.get('P_Q_H_Z_n1_L1_q10_k10')
pr(f"  K: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H951b: {'TAK' if okb else 'NIE'} ({int(okb)} / 1)")
pr("=== per bieg D / X: s (t <= 3e4), L_k (T), wychwyt, t05, J - n, t_k ===")
for nm in sorted(R):
    r = R[nm]
    if r is None: pr(f"  {nm}: brak"); continue
    if r['short']: pr(f"  {nm}: za malo cykli ({r['N']}) {r['st']}"); continue
    pr(f"  {nm}: s {f(r['s'], '+.3e')} | L_k {r['Lk']:.5f} (T {r['T']}) | wychwyt {'T' if r['cap'] else 'N'} | t05 {f(r['t05'], '.0f')} | J - n {r['J']:+.2e} | t_k {r['tend']:.0f}" + (f" | {r['st']}" if r['st'] else ''))
DS = ((1, 0.4), (1, 0.5), (2, 0.5), (2, 0.7), (2, 1.5)); XS = ((1, 0.4), (2, 0.7), (2, 1.0), (2, 1.3))
pr("=== H951d (GLOWNA D): |s| < 2e-8 / j.a. w 5 / 5 biegach D (KAPR 0, PSIP 1) ===")
okd = {}
for ch in CHS:
    rs = [R.get(nm_of('D', ch, n, Ls)) for n, Ls in DS]; okd[ch] = all(ok(r) and r['s'] is not None and abs(r['s']) < 2e-8 for r in rs)
    pr(f"  {ch}: " + ', '.join(f"n {n} {Ls}: {f(None if not ok(r) else r['s'], '+.2e')}" for (n, Ls), r in zip(DS, rs)) + f" {'T' if okd[ch] else 'N'}")
pr(f"H951d (GLOWNA D): " + ', '.join(f"{c} {'T' if okd[c] else 'N'}" for c in CHS) + f" -> {'TAK' if all(okd.values()) else 'NIE'}")
pr("=== H951x: wychwyt przy PSIP, starty 0,4 / 0,7 / 1,3 (1,0 raport) ===")
okx = {}
for ch in CHS:
    rs = [R.get(nm_of('X', ch, n, Ls)) for n, Ls in XS]; okx[ch] = all(ok(r) and r['cap'] for r, (n, Ls) in zip(rs, XS) if Ls != 1.0)
    pr(f"  {ch}: " + ', '.join(f"{Ls}: {'brak' if not ok(r) else ('T' if r['cap'] else 'N') + ' L_k ' + format(r['Lk'], '.4f') + ' t05 ' + f(r['t05'], '.0f')}" for (n, Ls), r in zip(XS, rs)) + f" {'T' if okx[ch] else 'N'}")
pr(f"H951x: " + ', '.join(f"{c} {'T' if okx[c] else 'N'}" for c in CHS) + f" -> {'TAK' if all(okx.values()) else 'NIE'}")
KT = {1: (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)), 2: (('k20', 2.0), ('k40', 4.0), ('k80', 8.0))}
def series(get, ch, n, q):
    rs = []
    for kt, v in KT[n]:
        b = get(f"{PRE[ch]}_n{n}_L1_q{q}_{kt}")
        if b is None: return None
        rs.append(meas(kt, b.decode().splitlines(), n, 0.5, v))
    try: return serq(rs)
    except Exception: return None
G = {}
for src, get in (('PSIP', lambda nm: raw('G_' + nm)), ('923', lambda nm: A923.get(nm))):
    for ch in ('Z', 'F0', 'F1'):
        for n in (1, 2):
            F = {q: series(get, ch, n, q) for q in QS}
            if any(F[q] is None for q in QS): G[(src, ch, n)] = None; continue
            Rr = np.mean([F[q]['Rr'] for q in QS]); dS = F[10]['dS']
            G[(src, ch, n)] = dict(R00=lim(F, 'R0'), P00=lim(F, 'P0'), Rr=Rr, dS=dS, held=all(F[q]['held'] for q in QS), pq=[F[q]['P0'] / dS for q in QS])
pr("=== G: granice (k -> 0, q -> 0) przy PSIP 1 wobec 923 (local923, ten sam program bez PSIP) ===")
for ch in ('Z', 'F0', 'F1'):
    for n in (1, 2):
        g, a = G.get(('PSIP', ch, n)), G.get(('923', ch, n))
        if g is None: pr(f"  {ch} ({n}, 1/2): brak"); continue
        pr(f"  {ch} ({n}, 1/2): R00/R_ref {g['R00'] / g['Rr']:.5f} (923 {f(None if a is None else a['R00'] / a['Rr'], '.5f')}; R00 - R00_923 {f(None if a is None else UEV(g['R00'] - a['R00']), '+.4f')} ueV)"
           f" | P00/dphi_S {g['P00'] / g['dS']:+.5f} (923 {f(None if a is None else a['P00'] / a['dS'], '+.5f')}; q 10 / 30 / 100 " + ' / '.join(f"{x:+.4f}" for x in g['pq']) + f") | trzymanie {'T' if g['held'] else 'N'}")
def gate(test): return {ch: all(G.get(('PSIP', ch, n)) is not None and test(G[('PSIP', ch, n)]) for n in (1, 2)) for ch in ('Z', 'F0', 'F1')}
oks = gate(lambda g: abs(g['R00'] / g['Rr'] - 1) <= 0.01); oka = gate(lambda g: g['P00'] > 0 and 0.99 <= g['P00'] / g['dS'] <= 1.01)
pr("=== H951s: energia |R00 / R_ref - 1| <= 0,01 ==="); pr(f"H951s: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in oks.items()) + f" -> {'TAK' if all(oks.values()) else 'NIE'}")
pr("=== H951a: precesja P00 / dphi_S w [0,99; 1,01] ==="); pr(f"H951a: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in oka.items()) + f" -> {'TAK' if all(oka.values()) else 'NIE'}")
pr("=== H951j: |J - n| < 1e-3 w D i X, trzymanie T w seriach G ===")
okj = {}
for ch in CHS:
    rs = [R.get(nm_of(a, ch, n, Ls)) for a, S_ in (('D', DS), ('X', XS)) for n, Ls in S_]; mx = max((abs(r['J']) for r in rs if ok(r)), default=None)
    gj = True if ch in ('pPs', 'oPs') else all(G.get(('PSIP', ch, n)) is not None and G[('PSIP', ch, n)]['held'] for n in (1, 2))
    okj[ch] = all(ok(r) for r in rs) and mx is not None and mx < 1e-3 and gj
    pr(f"  {ch}: max |J - n| {f(mx, '.2e')} | G trzymanie {'-' if ch in ('pPs', 'oPs') else ('T' if gj else 'N')} {'T' if okj[ch] else 'N'}")
pr(f"H951j: " + ', '.join(f"{c} {'T' if okj[c] else 'N'}" for c in CHS) + f" -> {'TAK' if all(okj.values()) else 'NIE'}")
pr("=== H951h: 0 STOP w 100 / 100 ===")
bad = []
for nm in ALL:
    b = raw(nm)
    if b is None or any(l.startswith('# STOP') for l in b.decode().splitlines()): bad.append(nm)
pr(f"  biegi {len(ALL)} | STOP / brak: {len(bad)} {bad if bad else ''}"); pr(f"H951h: {'TAK' if len(ALL) == 100 and not bad else 'NIE'}")
