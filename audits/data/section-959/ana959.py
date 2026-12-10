# Audit 959: L2 (iii) -- rules H959a, i, m, d + report (pre-registered in prereg959.txt).  Written after the prereg, during the runs.
# Definitions (L_k, spread, lock, t_cap) from ../section-953/ana953.py (exec of its part before the run table).
import os, math, tarfile, numpy as np
D959 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D959, '..', 'section-953', 'ana953.py')
exec(open(__file__).read().split('X = {(ch')[0]); D = D959; __file__ = os.path.join(D, 'ana959.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
AR = {}
with tarfile.open(os.path.join(D, '..', 'section-953', 'runs', 'runs953.tar.xz'), 'r|xz') as tf:
    for m in tf:
        b = os.path.basename(m.name)
        if b.endswith('.txt') and (b.endswith('_e030.txt') or b.endswith('_e050.txt')): AR[b[:-4]] = tf.extractfile(m).read()
def arn(arm, ch, n, e): return f"{arm}_{PRE[ch]}_n{n}_L1_q100_k{'10' if n == 1 else '40'}_e{round(100 * e):03d}"
def rows(b): return [l.split()[:13] for l in b.decode().splitlines() if l.strip() and not l.startswith('#')]
pr("=== H959a: A (D3 1 SOF 0 TILT 0, e 0,3) -- kolumny 1 - 13 = 953 (archiwum), ta sama liczba wierszy ===")
oka = {}
for ch in CHS:
    for n in (2, 1):
        b = raw(arn('A', ch, n, 0.3)); a = AR.get(arn('X', ch, n, 0.3))
        if b is None or a is None: pr(f"  {ch} n {n}: brak"); oka[(ch, n)] = False; continue
        ra, rb = rows(a), rows(b); same = ra == rb
        nd = sum(1 for x, y in zip(ra, rb) if x != y)
        pr(f"  {ch} n {n}: {'IDENT' if same else 'ROZNE'} (wiersze {len(rb)} / {len(ra)}, rozne {nd})"); oka[(ch, n)] = same
pr(f"H959a: " + ', '.join(f"{c} {'T' if oka[(c, 1)] and oka[(c, 2)] else 'N'}" for c in CHS) + f" -> {'TAK' if all(oka.values()) else 'NIE'} ({sum(oka.values())} / {len(oka)})")
SCH = CHS[1:]
def run_from_bytes(nm, b, n):
    global raw
    _raw = raw; raw = (lambda x: b if x == nm else _raw(x)); r = xrun(nm, n); raw = _raw; return r
B = {(ch, n): xrun(arn('B', ch, n, 0.5), n) for ch in SCH for n in (1, 2)}
X53 = {(ch, n): run_from_bytes(arn('X', ch, n, 0.5), AR[arn('X', ch, n, 0.5)], n) for ch in CHS for n in (1, 2) if arn('X', ch, n, 0.5) in AR}
def geo(nm):
    b = raw(nm)
    if b is None: return None
    h, c, _ = load(b.decode().splitlines())
    if 'nz' not in c: return None
    nz = np.array(c['nz']); Ln = np.array(c['Ln']) if 'Ln' in c else None
    return dict(th_end=math.degrees(math.acos(max(-1, min(1, nz[-1])))), th_max=math.degrees(math.acos(max(-1, min(1, nz.min())))), Ln=None if Ln is None else (Ln.max() - Ln.min()) / abs(Ln.mean()))
pr("=== per bieg B (D3 1 SOF 1 TILT 60, e 0,5) wobec 953 (ta sama linia, plasko) ===")
for (ch, n), r in B.items():
    nm = arn('B', ch, n, 0.5); o = X53.get((ch, n))
    if r is None: pr(f"  {nm}: brak"); continue
    if r['short']: pr(f"  {nm}: za malo cykli ({r['N']}) {r['st']}"); continue
    g = geo(nm)
    pr(f"  {nm}: L {r['L0']:.4f} -> {r['Lk']:.5f} (953 {f(o and o.get('Lk'), '.5f')}) | rozrzut {r['sp']:.4f} | blokada {'l+1/2 ' + str(r['D']) if r['lh'] else ('l+1 ' + str(r['D']) if r['lo'] else 'N')}"
       f" | t_cap {f(r['tc'], '.0f')} (953 {f(o and o.get('tc'), '.0f')}) t_k {r['tk']:.0f} | J - n {r['J']:+.2e} (953 {f(o and o.get('J'), '+.2e')})"
       + (f" | kat n-z koniec {g['th_end']:.3f} max {g['th_max']:.3f} st." + (f" | Ln rozrzut wzgl. {g['Ln']:.2e}" if g['Ln'] is not None else '') if g else '') + (f" | {r['st']}" if r['st'] else ''))
oki = {ch: all(B[(ch, n)] is not None and not B[(ch, n)]['short'] and B[(ch, n)]['lh'] for n in (1, 2)) for ch in SCH}
pr("=== H959i (GLOWNA I): B blokada przy l + 1/2 w 8 / 8 ===")
pr(f"H959i (GLOWNA I): " + ', '.join(f"{c} {'T' if oki[c] else 'N'}" for c in SCH) + f" -> {'TAK' if all(oki.values()) else 'NIE'} ({sum(B[(c, n)] is not None and not B[(c, n)]['short'] and B[(c, n)]['lh'] for c in SCH for n in (1, 2))} / 8)")
okm = {}
for ch in SCH:
    r = B[(ch, 1)]; okm[ch] = r is not None and not r['short'] and not r['st'] and r['tc'] is not None and r['tk'] >= 4 * r['tc']
pr("=== H959m: B n 1 -- 0 STOP i t_k >= 4 t_cap ===")
pr(f"H959m: " + ', '.join(f"{c} {'T' if okm[c] else 'N'}" for c in SCH) + f" -> {'TAK' if all(okm.values()) else 'NIE'}")
okd = {}
pr("=== H959d: |L_k(B) - L_k(953, e 0,5)| <= 1e-3 ===")
for ch in SCH:
    ds = []
    for n in (1, 2):
        r, o = B[(ch, n)], X53.get((ch, n))
        ds.append(None if (r is None or r['short'] or o is None or o['short']) else r['Lk'] - o['Lk'])
    okd[ch] = all(d is not None and abs(d) <= 1e-3 for d in ds); pr(f"  {ch}: n 1 {f(ds[0], '+.2e')}, n 2 {f(ds[1], '+.2e')}")
pr(f"H959d: " + ', '.join(f"{c} {'T' if okd[c] else 'N'}" for c in SCH) + f" -> {'TAK' if all(okd.values()) else 'NIE'}")
pr("=== RAPORT Z (bez spinu; D3 neutralne w ruchu, por. H959a): 953 e 0,5 ===")
for n in (1, 2):
    o = X53.get(('Z', n)); pr(f"  Z n {n}: L_k {f(o and o.get('Lk'), '.5f')} t_cap {f(o and o.get('tc'), '.0f')}")
