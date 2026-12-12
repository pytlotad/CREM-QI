# Audit 1017: rules H1017k, z, m, j, s + report t (pre-registered in prereg1017.txt).  Written before the results; classification as ../section-953/ana953.py.
import os, math, tarfile, numpy as np
D1017 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D1017, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D1017
O = os.path.join(D, 'out', 'runs')
PRE = {'Z': 'P_Q_H_Z', 'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1', 'pPs': 'P_P_P_pPs', 'oPs': 'P_P_P_oPs'}; CHS = tuple(PRE)
ST = ((1, 'k10', 0.3), (2, 'k40', 0.3), (2, 'k40', 0.9)); ARMS = ('A0', 'A2', 'AS')
def nm(arm, ch, n, k, e): return f"{arm}_X_{PRE[ch]}_n{n}_L1_q100_{k}_e{round(100 * e):03d}"
def raw(p): return open(p, 'rb').read() if os.path.exists(p) else None
def xrun(path, n):
    b = raw(path)
    if b is None: return None
    lines = b.decode().splitlines(); st = [l for l in lines if l.startswith('# STOP')]
    h, c, _ = load(lines); N = len(c['t']); r = dict(st=st, N=N)
    if N < 30: r.update(short=True); return r
    L = np.array(c['L']); t = np.array(c['t'])
    k = max(2, (N - 5) // 5); kk = L[N - k:]; Lk = kk.mean(); spread = kk.max() - kk.min()
    half = (0.5,) if n == 1 else (0.5, 1.5); one = (1.0,) if n == 1 else (1.0, 2.0)
    Dh = min(half, key=lambda a: abs(a - Lk)); Do = min(one, key=lambda a: abs(a - Lk))
    lh = spread < 0.01 and abs(Lk - Dh) < 0.01; lo = spread < 0.01 and abs(Lk - Do) < 0.01
    Dl = Dh if lh else (Do if lo else None); tc = None
    if Dl is not None:
        bad = np.where(np.abs(L - Dl) >= 0.01)[0]; tc = t[bad[-1] + 1] if len(bad) and bad[-1] + 1 < N else (t[0] if not len(bad) else None)
    r.update(short=False, Lk=Lk, sp=spread, lh=lh, lo=lo, D=Dl, tc=tc, tk=t[-1], L0=L[min(5, N - 1)],
             J=np.array(c['J_tot'])[N - k:].mean() - n, Jr=np.array(c['Jr'])[N - k:].mean() if 'Jr' in c else None, Lend=L[-1])
    return r
f = lambda x, s: 'brak' if x is None else format(x, s)
pr("=== H1017k: K (MAS 1, Z n 1 e 0,3, TEND 160000) = archiwum 953 bajtowo ===")
A = None
with tarfile.open(os.path.join(D, '..', 'section-953', 'runs', 'runs953.tar.xz'), 'r|xz') as tf:
    for m in tf:
        if os.path.basename(m.name) == 'X_P_Q_H_Z_n1_L1_q100_k10_e030.txt': A = tf.extractfile(m).read(); break
K = raw(os.path.join(O, 'K_X_P_Q_H_Z_n1_L1_q100_k10_e030.txt')); okk = A is not None and K == A
pr(f"  K: {'IDENT' if okk else 'ROZNE / brak'} (archiwum {'jest' if A is not None else 'brak'})"); pr(f"H1017k: {'TAK' if okk else 'NIE'}")
R = {(a, ch, n, e): xrun(os.path.join(O, nm(a, ch, n, k, e) + '.txt'), n) for a in ARMS for ch in CHS for n, k, e in ST}
ok = lambda r: r is not None and not r['short']
pr("=== per bieg: L (cykl 5) -> L_k, rozrzut, blokada, t_cap, t_k, J - n, J_r, L koncowe ===")
for (a, ch, n, e), r in R.items():
    tag = f"{a} {ch:3s} n {n} e {e}"
    if r is None: pr(f"  {tag}: brak"); continue
    if r['short']: pr(f"  {tag}: za malo cykli ({r['N']}) {r['st']}"); continue
    bl = ('l+1/2 ' + str(r['D'])) if r['lh'] else (('calk ' + str(r['D'])) if r['lo'] else 'N')
    pr(f"  {tag}: L {r['L0']:.4f} -> {r['Lk']:.5f} | rozrzut {r['sp']:.4f} | blokada {bl} | t_cap {f(r['tc'], '.0f')} t_k {r['tk']:.0f} | J - n {r['J']:+.2e} | J_r {f(r['Jr'], '.5f')} | L_end {r['Lend']:.5f}" + (f" | {r['st']}" if r['st'] else ''))
def cnt(a, key):
    per = {ch: sum(1 for n, k, e in ST if ok(R[(a, ch, n, e)]) and R[(a, ch, n, e)][key]) for ch in CHS}; return per, sum(per.values())
pr("=== H1017z: A0 (MAS 0) -- blokad przy l + 1/2 <= 3 / 15 ===")
pz, tz = cnt('A0', 'lh'); pzo, tzo = cnt('A0', 'lo')
pr(f"  l + 1/2: {pz} razem {tz} / 15; calkowite: {pzo} razem {tzo} / 15"); pr(f"H1017z: {'TAK' if tz <= 3 else 'NIE'}")
pr("=== H1017m (GLOWNA): A2 (MAS 2, SLIP pi) -- blokada l + 1/2 >= 13 / 15 i >= 2 / 3 w kazdym kanale ===")
pm, tm = cnt('A2', 'lh'); pmo, tmo = cnt('A2', 'lo')
okm = tm >= 13 and all(v >= 2 for v in pm.values())
pr(f"  l + 1/2: {pm} razem {tm} / 15; calkowite: {pmo} razem {tmo} / 15"); pr(f"H1017m (GLOWNA): {'TAK' if okm else 'NIE'}")
pr("=== H1017j: A2, biegi z blokada l + 1/2: |J - n| <= 1e-4 ===")
js = [(ch, n, e, R[('A2', ch, n, e)]['J']) for ch in CHS for n, k, e in ST if ok(R[('A2', ch, n, e)]) and R[('A2', ch, n, e)]['lh']]
okj = len(js) > 0 and all(abs(j) <= 1e-4 for *_, j in js)
pr("  " + ', '.join(f"{ch} n {n} e {e}: {j:+.2e}" for ch, n, e, j in js)); pr(f"H1017j: {'TAK' if okj else ('NIE' if js else 'NIE (brak blokad)')}")
pr("=== H1017s: AS - A2 (pary z blokada l + 1/2 w obu): srednie dL_k w [-0,0080; -0,0043] (przewidywanie -0,00617) ===")
ds = [(ch, n, e, R[('AS', ch, n, e)]['Lk'] - R[('A2', ch, n, e)]['Lk']) for ch in CHS for n, k, e in ST
      if ok(R[('AS', ch, n, e)]) and ok(R[('A2', ch, n, e)]) and R[('AS', ch, n, e)]['lh'] and R[('A2', ch, n, e)]['lh']]
if ds:
    mds = float(np.mean([d for *_, d in ds])); pr("  " + ', '.join(f"{ch} n {n} e {e}: {d:+.5f}" for ch, n, e, d in ds)); pr(f"  srednia {mds:+.5f} (N {len(ds)})")
    pr(f"H1017s: {'TAK' if -0.0080 <= mds <= -0.0043 else 'NIE'}")
else: pr("H1017s: NIE (brak par)")
pr("=== H1017t (raport): t_cap A2 / t_cap 953 (MAS 1) ===")
B = {}
with tarfile.open(os.path.join(D, '..', 'section-953', 'runs', 'runs953.tar.xz'), 'r|xz') as tf:
    want = {f"X_{PRE[ch]}_n{n}_L1_q100_{k}_e{round(100 * e):03d}.txt": (ch, n, e) for ch in CHS for n, k, e in ST}
    for m in tf:
        b = os.path.basename(m.name)
        if b in want:
            tmp = os.path.join('/tmp/claude-1000/s/069245006898/scratchpad', 'a953_' + b); open(tmp, 'wb').write(tf.extractfile(m).read()); B[want[b]] = xrun(tmp, want[b][1]); os.remove(tmp)
for ch in CHS:
    row = []
    for n, k, e in ST:
        a2 = R[('A2', ch, n, e)]; b = B.get((ch, n, e))
        row.append(f"n {n} e {e}: {f(a2['tc'] if ok(a2) else None, '.0f')} / {f(b['tc'] if b and ok(b) else None, '.0f')}")
    pr(f"  {ch}: " + ', '.join(row))
