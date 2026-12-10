# Audit 961: rules H961b, ii, i, d, j + report (pre-registered in prereg961.txt).  Written after the prereg, during the runs.
# Lock definitions from ../section-953/ana953.py; precession as in ../section-904/ana904.py (prec, Omega_A = k_s <r^-3>_K |J(0)|).
import os, math, tarfile, numpy as np
D961 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D961, '..', 'section-953', 'ana953.py')
exec(open(__file__).read().split('X = {(ch')[0]); D = D961; __file__ = os.path.join(D, 'ana961.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
AR = {}
for sec, pre, suf in (('953', 'X_', '_e050.txt'), ('959', 'B_P_F_H_F0_n2', '_e050.txt')):
    with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz'), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if b.startswith(pre) and b.endswith(suf): AR[b[:-4]] = tf.extractfile(m).read()
MU = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
def load904(b):
    hdr = None; rows = []; cols = None; stop = None
    for ln in b.decode().splitlines():
        if ln.startswith('# 904'): t = ln.split(); hdr = {t[i]: float(t[i + 1]) for i in range(2, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif ln.startswith('# STOP'): stop = ln.strip()[2:]
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows); return hdr, {c: q[:, i] for i, c in enumerate(cols)}, stop
def prec(c):
    t = c['t']; n = np.c_[c['nx'], c['ny'], c['nz']]; S1 = np.c_[c['S1x'], c['S1y'], c['S1z']]; S2 = np.c_[c['S2x'], c['S2y'], c['S2z']]
    J = c['Ln'][:, None] * n + S1 + S2; J0 = J[0]; dJ = np.max(np.linalg.norm(J - J0, axis=1)) / np.linalg.norm(J0)
    jh = J.mean(0); jh /= np.linalg.norm(jh); b1 = np.cross(jh, [0, 1, 0]); b1 /= np.linalg.norm(b1); b2 = np.cross(jh, b1)
    def rate(X):
        if np.max(np.linalg.norm(X - (X @ jh)[:, None] * jh, axis=1)) < 1e-12: return float('nan')
        return np.polyfit(t, np.unwrap(np.arctan2(X @ b2, X @ b1)), 1)[0]
    return dict(J0=np.linalg.norm(J0), dJ=dJ, On=rate(n), OS1=rate(S1), OS2=rate(S2), r3=c['r3m'].mean(), th=float(np.degrees(np.arccos(np.clip(n[:, 2], -1, 1)).max())))
pr("=== H961b: K (959 B F=0 n 2, SOF 1) na local961 = archiwum 959 bajtowo; SOF 0 / 1 = local952 (test przed biegami, UZUPELNIENIE) ===")
kb = raw('K_P_F_H_F0_n2_L1_q100_k40_e050'); okb = kb is not None and kb == AR.get('B_P_F_H_F0_n2_L1_q100_k40_e050')
pr(f"  K: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H961b: {'TAK' if okb else 'NIE'}")
pr("=== H961ii (bramka L2 (ii)): P (MODE 0, jeden spin, 60 st., SOF 2): |Omega_S / Omega_A - 1| <= 0,01 i |Omega_n / Omega_A - 1| <= 0,01 ===")
okii = True; okj = True
for sp in ('H', 'P'):
    for n in (1, 2):
        b = raw(f"P_{sp}_S1_n{n}_t60")
        if b is None: okii = okj = False; pr(f"  {sp} n {n}: brak"); continue
        h, c, st = load904(b)
        if st: okii = okj = False; pr(f"  {sp} n {n}: {st}"); continue
        q = prec(c); L0 = n * math.sqrt(1 - 0.36); OA = h['k2'] * MU[sp] ** 3 / (n ** 3 * L0 ** 3) * q['J0']; a = q['OS2'] / OA - 1; bb = q['On'] / OA - 1
        g = abs(a) <= 0.01 and abs(bb) <= 0.01; okii &= g; okj &= q['dJ'] <= 1e-3
        pr(f"  {sp} n {n}: Omega_A {OA:.6e}, Omega_S {q['OS2']:.6e} ({a:+.2e}), Omega_n {q['On']:.6e} ({bb:+.2e}), precesja {q['On'] * c['t'][-1]:.3f} rad, |dJ|/|J| {q['dJ']:.1e} {'T' if g else 'N'}")
pr(f"H961ii: {'TAK' if okii else 'NIE'}")
SCH = ('F0', 'F1', 'pPs', 'oPs'); nmL = lambda ch, n: f"L_{PRE[ch]}_n{n}_L1_q100_k{'10' if n == 1 else '40'}_e050"; nmX = lambda ch, n: 'X' + nmL(ch, n)[1:]
def run_from_bytes(nm, b, n):
    global raw
    _raw = raw; raw = (lambda x: b if x == nm else _raw(x)); r = xrun(nm, n); raw = _raw; return r
RL = {(ch, n): xrun(nmL(ch, n), n) for ch in SCH for n in (1, 2)}
RX = {(ch, n): run_from_bytes(nmX(ch, n), AR[nmX(ch, n)], n) for ch in SCH for n in (1, 2) if nmX(ch, n) in AR}
pr("=== per bieg L (SOF 2 TILT 60, e 0,5) wobec 953: L_k, rozrzut, blokada, t_cap, t_k, J - n | kat plaszczyzny max, Omega_n, |dJ|/|J| ===")
for (ch, n), r in RL.items():
    nm = nmL(ch, n); o = RX.get((ch, n))
    if r is None: pr(f"  {nm}: brak"); continue
    if r['short']: pr(f"  {nm}: za malo cykli ({r['N']}) {r['st']}"); continue
    h, c, st = load904(raw(nm)); q = prec(c); okj &= q['dJ'] <= 1e-3
    pr(f"  {ch} n {n}: L {r['L0']:.4f} -> {r['Lk']:.5f} (953 {f(o and o.get('Lk'), '.5f')}) | rozrzut {r['sp']:.4f} | blokada {'l+1/2 ' + str(r['D']) if r['lh'] else ('l+1' if r['lo'] else 'N')}"
       f" | t_cap {f(r['tc'], '.0f')} (953 {f(o and o.get('tc'), '.0f')}) t_k {r['tk']:.0f} | J - n {r['J']:+.2e} | kat max {q['th']:.2f} st., Omega_n {q['On']:.3e}, precesja {q['On'] * c['t'][-1]:.2f} rad, |dJ|/|J| {q['dJ']:.1e}" + (f" | {r['st']}" if r['st'] else ''))
oki = {}; okm = {}; okd = {}
for ch in SCH:
    rs = [RL[(ch, n)] for n in (1, 2)]; good = [r is not None and not r['short'] for r in rs]
    oki[ch] = all(good) and all(r['lh'] for r in rs)
    r1 = rs[0]; okm[ch] = good[0] and not r1['st'] and r1['tc'] is not None and r1['tk'] >= 4 * r1['tc']
    okd[ch] = all(good) and all(RX.get((ch, n)) is not None and abs(RL[(ch, n)]['Lk'] - RX[(ch, n)]['Lk']) <= 1e-3 for n in (1, 2))
pr("=== H961i (GLOWNA I, bramka L2 (iii)): blokada przy l + 1/2 w 8 / 8; n 1: 0 STOP i t_k >= 4 t_cap ===")
nI = sum(RL[(c, n)] is not None and not RL[(c, n)]['short'] and RL[(c, n)]['lh'] for c in SCH for n in (1, 2))
pr(f"  blokada: {nI} / 8; n 1 trzymanie: " + ', '.join(f"{c} {'T' if okm[c] else 'N'}" for c in SCH))
pr(f"H961i (GLOWNA I): " + ', '.join(f"{c} {'T' if oki[c] and okm[c] else 'N'}" for c in SCH) + f" -> {'TAK' if all(oki.values()) and all(okm.values()) else 'NIE'}")
pr("=== H961d: |L_k - L_k(953)| <= 1e-3 ===")
pr(f"H961d: " + ', '.join(f"{c} {'T' if okd[c] else 'N'}" for c in SCH) + f" -> {'TAK' if all(okd.values()) else 'NIE'}")
pr("=== H961j: |J(t) - J(0)| / |J(0)| <= 1e-3 (P i L) ===")
pr(f"H961j: {'TAK' if okj else 'NIE'}")
