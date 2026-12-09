# Audit 953: L1 gate with radial seed J_r >= 1/2 -- rules H953b, s, i, l, m, h + report (pre-registered in prereg953.txt).  Written before the runs; based on ana952.py (B part removed).
import os, math, tarfile, numpy as np
D953 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D953, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D953; __file__ = os.path.join(D, 'ana953.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
CH = {'P_Q_H_Z': 'Z', 'P_F_H_F0': 'F0', 'P_F_H_F1': 'F1', 'P_P_P_pPs': 'pPs', 'P_P_P_oPs': 'oPs'}; PRE = {v: k for k, v in CH.items()}; CHS = ('Z', 'F0', 'F1', 'pPs', 'oPs')
LOG = os.path.join(D, 'out', 'runs953.log')
ALL = [l.split()[0] for l in open(LOG) if len(l.split()) > 5 and l.split()[0][:2] in ('X_', 'K_')] if os.path.exists(LOG) else []
def raw(nm):
    p = os.path.join(O, nm + '.txt'); return open(p, 'rb').read() if os.path.exists(p) else None
f = lambda x, s: 'brak' if x is None else format(x, s)
ES = (0.0, 0.1, 0.3, 0.5, 0.7, 0.9); LS = lambda n, e: (n - 0.5) * math.sqrt(1 - e * e)
def xname(ch, n, e): return f"X_{PRE[ch]}_n{n}_L1_q100_k{'10' if n == 1 else '40'}_e{round(100 * e):03d}"
def bname(ch, n, Lt, k): return f"B_{PRE[ch]}_n{n}_{Lt}_q100_{k}"
def parse(nm):
    b = raw(nm)
    if b is None: return None
    lines = b.decode().splitlines(); st = [l for l in lines if l.startswith('# STOP')]
    h, c, _ = load(lines); hd = [l for l in lines if l.startswith('# 871 ')][0].split()
    M1, M2 = float(hd[hd.index('M1') + 1]), float(hd[hd.index('M2') + 1])
    return dict(c=c, st=st, mu=M1 * M2 / (M1 + M2), N=len(c['t']))
def xrun(nm, n):
    p = parse(nm)
    if p is None: return None
    c = p['c']; L = np.array(c['L']); t = np.array(c['t']); N = p['N']; r = dict(nm=nm, st=p['st'], N=N)
    if N < 30: r.update(short=True); return r
    k = max(2, (N - 5) // 5); kk = L[N - k:]; Lk = kk.mean(); spread = kk.max() - kk.min()
    half = (0.5,) if n == 1 else (0.5, 1.5); one = (1.0,) if n == 1 else (1.0, 2.0)
    Dh = min(half, key=lambda a: abs(a - Lk)); Do = min(one, key=lambda a: abs(a - Lk))
    lh = spread < 0.01 and abs(Lk - Dh) < 0.01; lo = spread < 0.01 and abs(Lk - Do) < 0.01
    Dl = Dh if lh else (Do if lo else None); tc = None
    if Dl is not None:
        bad = np.where(np.abs(L - Dl) >= 0.01)[0]; tc = t[bad[-1] + 1] if len(bad) and bad[-1] + 1 < N else (t[0] if not len(bad) else None)
    Jr = np.array(c['Jr']) if 'Jr' in c else None
    r.update(short=False, Lk=Lk, sp=spread, lh=lh, lo=lo, D=Dl, tc=tc, tk=t[-1], L0=L[min(5, N - 1)], Jr0=None if Jr is None else Jr[min(5, N - 1)], sl=np.polyfit(t[5:], L[5:], 1)[0],
             J=np.array(c['J_tot'])[N - k:].mean() - n, Jr=None if Jr is None else Jr[N - k:].mean())
    return r
X = {(ch, n, e): xrun(xname(ch, n, e), n) for ch in CHS for n in (1, 2) for e in ES}
ok = lambda r: r is not None and not r['short']
pr("=== H953b: K (linia 923 Z 1S q 10 k 1) = archiwum 923 bajtowo ===")
A = None
for part in ('runs923_1.tar.xz', 'runs923_2.tar.xz'):
    with tarfile.open(os.path.join(D, '..', 'section-923', 'runs', part), 'r|xz') as tf:
        for m in tf:
            if os.path.basename(m.name) == 'P_Q_H_Z_n1_L1_q10_k10.txt': A = tf.extractfile(m).read(); break
    if A is not None: break
okb = raw('K_P_Q_H_Z_n1_L1_q10_k10') is not None and raw('K_P_Q_H_Z_n1_L1_q10_k10') == A
pr(f"  K: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H953b: {'TAK' if okb else 'NIE'} ({int(okb)} / 1)")
pr("=== per bieg X: L_start (cykl 5) -> L_k, rozrzut, blokada (l + 1/2 / l + 1), t_cap, t_k, J - n, J_r, nachylenie ===")
for (ch, n, e), r in X.items():
    nm = xname(ch, n, e)
    if r is None: pr(f"  {nm}: brak"); continue
    if r['short']: pr(f"  {nm}: za malo cykli ({r['N']}) {r['st']}"); continue
    pr(f"  {nm}: L {r['L0']:.4f} -> {r['Lk']:.5f} | rozrzut {r['sp']:.4f} | blokada {'l+1/2 ' + str(r['D']) if r['lh'] else ('l+1 ' + str(r['D']) if r['lo'] else 'N')} | t_cap {f(r['tc'], '.0f')} t_k {r['tk']:.0f}"
       f" | J - n {r['J']:+.2e} J_r {f(r['Jr'], '.5f')} | nachyl {r['sl']:+.2e}" + (f" | {r['st']}" if r['st'] else ''))
pr("=== H953s: zarodek -- |L(cykl 5) - L_start| <= 0,01 i J_r(cykl 5) >= 0,49 (biegi X bez STOP) ===")
oks = {}
for ch in CHS:
    rs = [(n, e, X[(ch, n, e)]) for n in (1, 2) for e in ES]; rs = [(n, e, r) for n, e, r in rs if ok(r) and not r['st']]
    bads = [(n, e) for n, e, r in rs if not (abs(r['L0'] - LS(n, e)) <= 0.01 and r['Jr0'] is not None and r['Jr0'] >= 0.49)]
    oks[ch] = len(rs) > 0 and not bads
    pr(f"  {ch}: {len(rs) - len(bads)} / {len(rs)}" + (f" zle: {bads}" if bads else '') + ' | ' + ', '.join(f"n {n} e {e}: {r['L0']:.4f} / {LS(n, e):.4f} J_r {f(r['Jr0'], '.3f')}" for n, e, r in rs))
pr(f"H953s: " + ', '.join(f"{c} {'T' if oks[c] else 'N'}" for c in CHS) + f" -> {'TAK' if all(oks.values()) else 'NIE'}")
pr("=== H953i (GLOWNA I, bramka (i)): blokada w dyskretnym L w >= 90 % biegow X kazdego kanalu (>= 11 / 12) ===")
oki = {}
for ch in CHS:
    rs = [X[(ch, n, e)] for n in (1, 2) for e in ES]; m = sum(1 for r in rs if ok(r) and (r['lh'] or r['lo'])); oki[ch] = m >= 0.9 * len(rs)
    pr(f"  {ch}: {m} / {len(rs)} (" + ', '.join(f"n {n} e {e}: {'T' if ok(X[(ch, n, e)]) and (X[(ch, n, e)]['lh'] or X[(ch, n, e)]['lo']) else 'N'}" for n in (1, 2) for e in ES) + ")")
pr(f"H953i (GLOWNA I): " + ', '.join(f"{c} {'T' if oki[c] else 'N'}" for c in CHS) + f" -> {'TAK' if all(oki.values()) else 'NIE'}")
pr("=== H953l (bramka (ii)): blokady tylko przy l + 1/2 ===")
okl = {}
for ch in CHS:
    rs = [X[(ch, n, e)] for n in (1, 2) for e in ES if ok(X[(ch, n, e)])]; nh = sum(r['lh'] for r in rs); no = sum(r['lo'] for r in rs); okl[ch] = nh > 0 and no == 0
    pr(f"  {ch}: l + 1/2 {nh}, l + 1 {no}")
pr(f"H953l: " + ', '.join(f"{c} {'T' if okl[c] else 'N'}" for c in CHS) + f" -> {'TAK' if all(okl.values()) else 'NIE'}")
pr("=== H953m (bramka (iii)): n 1, biegi z blokada: 0 STOP i t_k >= 4 t_cap ===")
okm = {}
for ch in CHS:
    rs = [(e, X[(ch, 1, e)]) for e in ES]; cap = [(e, r) for e, r in rs if ok(r) and (r['lh'] or r['lo'])]
    okm[ch] = len(cap) > 0 and all(not r['st'] and r['tc'] is not None and r['tk'] >= 4 * r['tc'] for e, r in cap)
    pr(f"  {ch}: " + (', '.join(f"e {e}: t_cap {f(r['tc'], '.0f')} t_k / t_cap {f(None if not r['tc'] else r['tk'] / r['tc'], '.2f')}" for e, r in cap) or 'brak blokad') + f" {'T' if okm[ch] else 'N'}")
pr(f"H953m: " + ', '.join(f"{c} {'T' if okm[c] else 'N'}" for c in CHS) + f" -> {'TAK' if all(okm.values()) else 'NIE'}")
pr("=== H953h: 0 STOP poza n 1 e 0,9 (X 59 / 60 + K) ===")
bad = [nm for nm in ALL if raw(nm) is None or any(l.startswith('# STOP') for l in raw(nm).decode().splitlines())]
pr(f"  biegi {len(ALL)} | STOP / brak: {len(bad)} {bad if bad else ''}"); pr(f"H953h: {'TAK' if len(ALL) == 61 and all('_n1_' in b and b.endswith('_e090') for b in bad) else 'NIE'}")
