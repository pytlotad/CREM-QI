# Audit 962: rules H962b, h, j, g + report (pre-registered in prereg962.txt).  Written after the prereg, during the runs.
# Machinery (meas / held / ser / MHZ / An / hdr) from ../section-955/ana955.py (exec of its part before the rules); 955 P1 / P0 from its archives.
import os, math, tarfile, numpy as np
D962 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D962, '..', 'section-955', 'ana955.py')
exec(open(__file__).read().split('pr("=== H955b')[0]); D = D962; __file__ = os.path.join(D, 'ana962.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs'))
A955 = {}
for part in ('runs955_1.tar.xz', 'runs955_2.tar.xz'):
    with tarfile.open(os.path.join(D, '..', 'section-955', 'runs', part), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if b.endswith('.txt') and (b.startswith('P1_') or b.startswith('P0_')): A955[b[:-4]] = tf.extractfile(m).read()
_raw = raw
def raw(arm, nm):
    if arm in ('P1', 'P0'): return A955.get(f"{arm}_{nm}")
    p = os.path.join(O, f"{arm}_{nm}.txt"); return open(p, 'rb').read() if os.path.exists(p) else None
def ser(arm, ch, n, q):   # as ../section-955/ana955.py
    rs = []
    for kt, v in KT[n]:
        b = raw(arm, nmof(ch, n, q, kt))
        if b is None: return None
        rs.append(meas(kt, b.decode().splitlines(), n, 0.5, v))
    if any('Ek' not in r for r in rs): return dict(bad=True, rs=rs)
    k = [r['k'] for r in rs]; f0 = lambda key: np.polyfit(k, [r[key] for r in rs], 1)[1]
    return dict(bad=False, rs=rs, E0=f0('Ek'), J0=f0('Jt'), L0=f0('Lk'), R0=f0('D'), held=all(held(r) for r in rs), st=[r['st'] for r in rs if r['st']])
MM = lambda v: 299792458e3 / (v * 1e6)
pr("=== H962b: K (p-Ps 1S q 10 k 1, ANN 1, P_T 0) = 955 P1 bajtowo bez linii '# 962'; ANN 0 = local955 (test przed biegami) ===")
kn = nmof('pPs', 1, 10, 'k10'); kb = raw('K', kn); ref = raw('P1', kn)
strip = lambda b: b'\n'.join(l for l in b.split(b'\n') if not l.startswith(b'# 962'))
okb = kb is not None and ref is not None and strip(kb) == ref
pr(f"  K: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H962b: {'TAK' if okb else 'NIE'}")
S = {}
for n in (1, 2):
    S[('N', 'oPs', n)] = ser('N', 'oPs', n, 10)
    for arm in ('P1', 'P0'):
        for ch in PCH: S[(arm, ch, n)] = ser(arm, ch, n, 10)
pr("=== per seria (q 10, k -> 0): E0, J0 - n, L0 - 1/2; trzymanie ===")
for (arm, ch, n), g in S.items():
    if g is None: pr(f"  {arm} {ch} {n}S: brak"); continue
    if g['bad']: pr(f"  {arm} {ch} {n}S: za malo cykli / STOP"); continue
    pr(f"  {arm:2s} {ch:3s} {n}S: E0 {g['E0']:+.12e} | J0 - n {g['J0'] - n:+.4e} | L0 - 1/2 {g['L0'] - 0.5:+.3e} | trzymanie {'T' if g['held'] else 'N'}" + (f" | {g['st']}" if g['st'] else ''))
okh = all(S[('N', 'oPs', n)] is not None and not S[('N', 'oPs', n)]['bad'] and not S[('N', 'oPs', n)]['st'] and S[('N', 'oPs', n)]['held'] for n in (1, 2))
pr("=== H962h: 0 STOP i trzymanie w 6 biegach N ==="); pr(f"H962h: {'TAK' if okh else 'NIE'}")
def dja_c(b):
    h = hdr(b); mu = h['M1'] * h['M2'] / (h['M1'] + h['M2']); return 2 * mu ** 2 / (h['M1'] * h['M2'] * h['C'] ** 2), mu
pr("=== H962j: dJ_a / dJ_a,c w [0,98; 1,02] (dJ_a = J0(N o-Ps) - J0(955 P1 o-Ps)); dE_a / dE_a,c ===")
okj = True; DL = {}
for n in (1, 2):
    a, b = S[('N', 'oPs', n)], S[('P1', 'oPs', n)]
    if a is None or b is None or a['bad'] or b['bad']: okj = False; pr(f"  {n}S: brak"); continue
    b0 = raw('N', nmof('oPs', n, 10, KT[n][0][0])); djc, mu = dja_c(b0); dEc = mu * djc / n ** 3
    rj = (a['J0'] - b['J0']) / djc; re = (a['E0'] - b['E0']) / dEc; g = 0.98 <= rj <= 1.02; okj &= g
    pr(f"  {n}S: dJ_a / dJ_a,c {rj:.5f} | dE_a {MHZ(a['E0'] - b['E0']):+.3f} MHz, cel {MHZ(dEc):+.3f} MHz, dE_a / dE_a,c {re:.5f} {'T' if g else 'N'}")
pr(f"H962j: {'TAK' if okj else 'NIE'}")
pr("=== H962g (GLOWNA G, L6 stopien 1): Delta(1S) = dE_oPs(HFC + ANN) - dE_pPs(HFC) > 0 i |Delta / Ritter 1984 - 1| <= 0,10 ===")
for n in (1, 2):
    a, p1, p0o, p0p, c1 = S[('N', 'oPs', n)], S[('P1', 'pPs', n)], S[('P0', 'oPs', n)], S[('P0', 'pPs', n)], S[('P1', 'oPs', n)]
    if any(x is None or x['bad'] for x in (a, p1, p0o, p0p, c1)): pr(f"  {n}S: brak"); continue
    dl = MHZ((a['E0'] - p0o['E0']) - (p1['E0'] - p0p['E0'])); dc = MHZ((c1['E0'] - p0o['E0']) - (p1['E0'] - p0p['E0'])); DL[n] = dl
    pr(f"  Delta({n}S) {dl:.3f} MHz = {MM(dl):.4f} mm = {MZ2E(dl):.4f} ueV | kontakt (955) {dc:.3f} MHz, anihilacja {dl - dc:.3f} MHz (udzial {(dl - dc) / dl:.4f}, QED najnizszy rzad 3/7 bez g)"
       + (f" | wobec Ritter 1984 {RIT} MHz: {dl - RIT:+.3f} MHz = {(dl / RIT - 1):+.4e} = {MZ2E(dl - RIT):+.4f} ueV" if n == 1 else ''))
okg = 1 in DL and DL[1] > 0 and abs(DL[1] / RIT - 1) <= 0.10
pr(f"H962g (GLOWNA G): {'TAK' if okg else 'NIE'}")
if 1 in DL and 2 in DL: pr(f"RAPORT: 8 Delta(2S) / Delta(1S) {8 * DL[2] / DL[1]:.5f}")
