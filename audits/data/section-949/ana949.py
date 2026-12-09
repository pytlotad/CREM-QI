# Audit 949: rules H949b, t, j, q, h + report (pre-registered in prereg949.txt).  Written after the start of the runs, before the results.
# Per run from the cycle rows: Lc (column L), J_tot, Jr, t.  q 100 of the Q series and the 948 controls from ../section-948/runs/runs948.tar.xz.
import os, math, tarfile, numpy as np
D949 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D949, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D949; __file__ = os.path.join(D, 'ana949.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
CH = {'P_Q_H_Z': 'Z', 'P_F_H_F0': 'F0', 'P_F_H_F1': 'F1', 'P_P_P_pPs': 'pPs', 'P_P_P_oPs': 'oPs'}; PRE = {v: k for k, v in CH.items()}; CHS = ('Z', 'F0', 'F1', 'pPs', 'oPs')
LOG = os.path.join(D, 'out', 'runs949.log')
ALL = [l.split()[0] for l in open(LOG) if l.split() and l.split()[0][:2] in ('T_', 'Q_', 'Z_') and len(l.split()) > 5] if os.path.exists(LOG) else []
A948 = {}
with tarfile.open(os.path.join(D, '..', 'section-948', 'runs', 'runs948.tar.xz'), 'r|xz') as tf:
    for m in tf:
        b = os.path.basename(m.name)
        if b.endswith('.txt') and b[:2] in ('X_', 'Z_'): A948[b[:-4]] = tf.extractfile(m).read()
def raw(nm):
    p = os.path.join(O, nm + '.txt')
    if os.path.exists(p): return open(p, 'rb').read()
    return A948.get(nm) if nm.startswith('X_') else None
def info(nm):
    t = nm.split('_'); return t[0], CH['_'.join(t[1:5])], int(t[5][1:]), int(t[7][1:]), int(t[-1][1:]) / 100
def run(nm, b):
    if b is None: return None
    lines = b.decode().splitlines(); st = [l for l in lines if l.startswith('# STOP')]
    h, c, _ = load(lines); arm, ch, n, q, Ls = info(nm); L = np.array(c['L']); t = np.array(c['t']); N = len(L)
    r = dict(nm=nm, arm=arm, ch=ch, n=n, q=q, Ls=Ls, st=st, N=N)
    if N < 30: r.update(short=True); return r
    m = N - 5; w = max(2, m // 5); p = L[5:5 + w]; k = L[N - w:]
    Lk = k.mean(); allowed = (0.5,) if n == 1 else (0.5, 1.5); T = min(allowed, key=lambda a: abs(a - Lk)); Ts = min(allowed, key=lambda a: abs(a - Ls))
    cap = abs(Lk - T) < 0.01 and (k.max() - k.min()) < 0.02
    near = np.where(np.abs(L - Ts) < 0.05)[0]; t05 = t[near[0]] if len(near) else None
    sel = (t >= 5400) & (t <= 6600); d1 = abs(L[sel].mean() - Ts) if sel.any() else None; v = (abs(Ls - Ts) - d1) / 6000 if d1 is not None else None
    sl = np.polyfit(t, L, 1)[0]
    Jt = np.array(c['J_tot']); Jr = np.array(c['Jr']) if 'Jr' in c else None
    prof = [L[(t >= a - 600) & (t <= a + 600)].mean() if ((t >= a - 600) & (t <= a + 600)).any() else None for a in range(0, int(t[-1]) + 1, 20000)]
    r.update(short=False, Lk=Lk, T=T, Ts=Ts, Ap=(p.max() - p.min()) / 2, Ak=(k.max() - k.min()) / 2, cap=cap, t05=t05, v=v, sl=sl,
             J=Jt[N - w:].mean() - n, Jr=Jr[N - w:].mean() if Jr is not None else None, tend=t[-1], prof=prof)
    return r
f = lambda x, s: 'brak' if x is None else format(x, s)
def nm_of(arm, ch, n, Ls, q): return f"{arm}_{PRE[ch]}_n{n}_L1_q{q}_k{'10' if n == 1 else '40'}_s{round(100 * Ls):03d}"
R = {nm: run(nm, raw(nm)) for nm in ALL}
ST = ((1, 0.4), (2, 0.7), (2, 1.3))
for ch in CHS:
    for n, Ls in ST:
        x = nm_of('X', ch, n, Ls, 100); R[x] = run(x, A948.get(x))
pr("=== H949b: kontrole Z wspolne z 948 bajtowo ===")
B4 = [nm_of('Z', 'Z', 1, 0.4, 100), nm_of('Z', 'Z', 2, 0.7, 100), nm_of('Z', 'Z', 2, 1.3, 100), nm_of('Z', 'oPs', 2, 1.3, 100)]
okb = 0
for nm in B4:
    p = os.path.join(O, nm + '.txt'); same = os.path.exists(p) and nm in A948 and open(p, 'rb').read() == A948[nm]; okb += same
    pr(f"  {nm}: {'IDENT' if same else 'ROZNE / brak'}")
pr(f"H949b: {'TAK' if okb == 4 else 'NIE'} ({okb} / 4)")
pr("=== per bieg: L_s -> L_k (T), wychwyt, A_p -> A_k, J - n, J_r, t05, v, nachylenie, profil Lc co 2e4 ===")
for nm in ALL + [nm_of('X', ch, n, Ls, 100) for ch in CHS for n, Ls in ST]:
    r = R.get(nm)
    if r is None: pr(f"  {nm}: brak"); continue
    if r['short']: pr(f"  {nm}: za malo cykli ({r['N']}) {r['st']}"); continue
    pr(f"  {nm}: L_s {r['Ls']:.2f} -> L_k {r['Lk']:.5f} (T {r['T']}) | wychwyt {'T' if r['cap'] else 'N'} | A {r['Ap']:.4f} -> {r['Ak']:.4f} | J - n {r['J']:+.2e} J_r {f(r['Jr'], '.5f')}"
       f" | t05 {f(r['t05'], '.0f')} | v {f(r['v'], '+.3e')} | nachyl {r['sl']:+.2e} | t_k {r['tend']:.0f}" + (f" | profil {' '.join(f(x, '.4f') for x in r['prof'])}" if r['arm'] == 'T' else '') + (f" | {r['st']}" if r['st'] else ''))
TR = [R[nm] for nm in ALL if nm.startswith('T_')]
pr("=== H949t (GLOWNA T): 8 biegow T z wychwytem do 3/2 przy TEND 2,4e5 ===")
okt = {}
for ch in CHS:
    rs = [r for r in TR if r is not None and r['ch'] == ch]; ok = [r for r in rs if not r['short'] and r['cap'] and r['T'] == 1.5 and r['tend'] > 2.3e5]
    okt[ch] = len(rs) > 0 and len(ok) == len(rs); pr(f"  {ch}: {len(ok)} / {len(rs)}")
pr(f"H949t (GLOWNA T): " + ', '.join(f"{c} {'T' if okt[c] else 'N'}" for c in CHS) + f" -> {'TAK' if all(okt.values()) and len(TR) == 8 else 'NIE'}")
pr("=== H949j: biegi T |J - n| < 1e-3 ===")
okj = {}
for ch in CHS:
    rs = [r for r in TR if r is not None and r['ch'] == ch]; okj[ch] = len(rs) > 0 and all(not r['short'] and abs(r['J']) < 1e-3 for r in rs)
    pr(f"  {ch}: " + ', '.join(f"{r['nm'][-4:]} {f(None if r['short'] else r['J'], '+.2e')}" for r in rs))
pr(f"H949j: " + ', '.join(f"{c} {'T' if okj[c] else 'N'}" for c in CHS) + f" -> {'TAK' if all(okj.values()) else 'NIE'}")
pr("=== H949q: tempo netto v_n = v(q) - v(KAPR 0) > 0 przy q 10 / 30 / 100, wykladnik p w [0,8; 1,2] ===")
okq = {ch: True for ch in CHS}
for ch in CHS:
    for n, Ls in ST:
        z = R.get(nm_of('Z', ch, n, Ls, 100)); vz = None if z is None or z['short'] else z['v']
        vs = []
        for q in (10, 30, 100):
            r = R.get(nm_of('X' if q == 100 else 'Q', ch, n, Ls, q)); vs.append(None if r is None or r['short'] or r['v'] is None or vz is None else r['v'] - vz)
        p = math.nan
        if None not in vs and all(x > 0 for x in vs): p = np.polyfit(np.log([10, 30, 100]), np.log(vs), 1)[0]
        ok = not math.isnan(p) and 0.8 <= p <= 1.2; okq[ch] &= ok
        t05 = [None if R.get(nm_of('X' if q == 100 else 'Q', ch, n, Ls, q)) is None else R[nm_of('X' if q == 100 else 'Q', ch, n, Ls, q)].get('t05') for q in (10, 30, 100)]
        pr(f"  {ch} n {n} L_s {Ls}: v(KAPR 0) {f(vz, '+.3e')} | v_n q 10 / 30 / 100 " + ' / '.join(f(x, '+.3e') for x in vs) + f" | p {f(None if math.isnan(p) else p, '.3f')} {'T' if ok else 'N'}"
           + " | t05 q 10 / 30 / 100 " + ' / '.join(f(x, '.0f') for x in t05) + " | t05 q / 100 " + ' / '.join(f(None if x is None else x * q / 100, '.0f') for x, q in zip(t05, (10, 30, 100))))
pr(f"H949q: " + ', '.join(f"{c} {'T' if okq[c] else 'N'}" for c in CHS) + f" -> {'TAK' if all(okq.values()) else 'NIE'}")
pr("=== raport: kontrole KAPR 0 -- nachylenie dryfu (j.a.^-1) ===")
for ch in CHS:
    pr(f"  {ch}: " + ', '.join(f"n {n} {Ls}: {f(None if R.get(nm_of('Z', ch, n, Ls, 100)) is None or R[nm_of('Z', ch, n, Ls, 100)]['short'] else R[nm_of('Z', ch, n, Ls, 100)]['sl'], '+.2e')}" for n, Ls in ST))
pr("=== H949h: 0 STOP w 53 / 53 ===")
bad = [nm for nm in ALL if R[nm] is None or R[nm]['short'] or R[nm]['st']]
pr(f"  biegi {len(ALL)} | STOP / brak / krotkie: {len(bad)} {bad if bad else ''}"); pr(f"H949h: {'TAK' if len(ALL) == 53 and not bad else 'NIE'}")
