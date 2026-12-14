# Audit 1079: rules H1079d, s, p, z (pre-registered in prereg1079.txt).  Free MODE 1 runs from archives 1076, 1077, 1078.
import os, math, tarfile, numpy as np
D1079 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D1079, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D1079
_load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
AI = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', 'p912_proton_A.txt'))}['alpha_inv']; s2 = (137.0 / AI) ** 2
MHZ = lambda x: s2 * x * HA_MHZ
TXT = {}
for sec in ('1076', '1077', '1078'):
    with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz'), 'r|xz') as tf:
        for m in tf:
            b = os.path.basename(m.name)
            if b.endswith('.txt'): TXT[b[:-4]] = tf.extractfile(m).read().decode().splitlines()
OR = ((3, 3.0), (3, 2.5), (3, 2.0), (3, 1.5), (2, 2.0), (2, 1.5), (2, 1.0))
def an(name, n, L):
    h, c, st = load(TXT[name]); M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M
    ok = np.isfinite(c['EJ']) & np.isfinite(c['J_tot']); last = int(np.where(ok)[0][-1]) + 1
    J, E, Lc, t = c['J_tot'][:last], c['EJ'][:last], c['L'][:last], c['t'][:last]
    Dc = E + mu / (2 * J * J) - np.array([Rref(mu, M, h['C'], j, l) for j, l in zip(J, Lc)])
    Rw, sw = [], []
    for i in range(3, 10):
        a, b = i * last // 10, (i + 1) * last // 10; Rw.append(Dc[a:b].mean()); sw.append(np.polyfit(t[a:b], E[a:b], 1)[0])
    Rw, sw = np.array(Rw), np.array(sw)
    A = np.vstack([np.ones(7), sw]).T; cf, res, *_ = np.linalg.lstsq(A, Rw, rcond=None); dof = 5
    s2r = float(res[0]) / dof if len(res) else float(np.sum((Rw - A @ cf) ** 2)) / dof; cov = s2r * np.linalg.inv(A.T @ A)
    k0 = 3 * last // 10; vp = np.cumsum(c['dtheta-2pi'][:last])[k0:]; y = Dc[k0:]
    B = np.vstack([np.ones(len(y)), np.cos(vp), np.sin(vp)]).T; cp, *_ = np.linalg.lstsq(B, y, rcond=None); rr = y - B @ cp
    covp = float(np.sum(rr ** 2)) / (len(y) - 3) * np.linalg.pinv(B.T @ B); amp = math.hypot(cp[1], cp[2])
    samp = math.sqrt((cp[1] ** 2 * covp[1, 1] + cp[2] ** 2 * covp[2, 2] + 2 * cp[1] * cp[2] * covp[1, 2])) / amp if amp > 0 else float('nan')
    sEj = c['sEj'][last - 1] if 'sEj' in c else float('nan'); nprec = abs(vp[-1] - vp[0]) / (2 * math.pi)
    return dict(R=Rw.mean(), sR=Rw.std(ddof=1) / math.sqrt(7), R0=cf[0], sR0=math.sqrt(cov[0, 0]), beta=cf[1], R0p=cp[0], amp=amp, samp=samp, sEj=sEj, nprec=nprec)
RES = {}
for v in ('F', 'A', 'B', 'C', 'H'):
    pr(f"=== {v} ({ {'F': '1076 baza', 'A': '1077 LL 0', 'B': '1077 XRET 0', 'C': '1077 SAVG 0', 'H': '1078 H/2'}[v]}) ===")
    for n, L in OR:
        r = an(f'{v}_n{n}_L{int(2 * L)}', n, L); RES[(v, n, L)] = r
        pr(f"  n {n} L {L}: R {MHZ(r['R']):+8.3f}+-{MHZ(r['sR']):.3f} | R0 (dryf) {MHZ(r['R0']):+8.3f}+-{MHZ(r['sR0']):.3f} (beta {r['beta']:+.3e}) | R0p {MHZ(r['R0p']):+8.3f} amp faza {MHZ(r['amp']):.3f}+-{MHZ(r['samp']):.3f}"
           f" (obroty precesji {r['nprec']:.3f}) | sEj {MHZ(r['sEj']):.1f} MHz")
def band(v, key):
    rel = [MHZ(RES[(v, 3, L)][key] - RES[(v, 3, 3.0)][key]) for L in (2.5, 2.0, 1.5)]; return max(rel) - min(rel), rel
pr('=== H1079d (GLOWNA D) ===')
bd, rel = band('F', 'R0'); okd = bd < 5; pr(f"  baza: pasmo R0 n 3 {bd:.3f} MHz (" + ' / '.join(f'{x:+.3f}' for x in rel) + f"); bez korekty {band('F', 'R')[0]:.3f}"); pr(f"H1079d: {'TAK' if okd else 'NIE'}")
pr('=== H1079s (GLOWNA S): R0 przy H i H/2 ===')
oks = True
for n, L in OR:
    if L == n: continue
    a, b = RES[('F', n, L)], RES[('H', n, L)]; d = MHZ(b['R0'] - a['R0']); s = MHZ(math.hypot(a['sR0'], b['sR0'])); ok = abs(d) <= max(5, 3 * s); oks &= ok
    pr(f"  n {n} L {L}: R0 H {MHZ(a['R0']):+.3f} | H/2 {MHZ(b['R0']):+.3f} | roznica {d:+.3f} +- {s:.3f} {'T' if ok else 'N'}")
pr(f"H1079s: {'TAK' if oks else 'NIE'}")
pr('=== H1079p ===')
np_ = sum(1 for n, L in OR if L != n and RES[('F', n, L)]['amp'] > 3 * RES[('F', n, L)]['samp'] and MHZ(RES[('F', n, L)]['amp']) > 5); okp = np_ >= 2
pr(f"  baza: {np_}/5 orbit z amplituda fazy > 3 sigma i > 5 MHz"); pr(f"H1079p: {'TAK' if okp else 'NIE'}")
pr('=== H1079z (raport) ===')
pr('  sEj baza (MHz): ' + ' | '.join(f"n {n} L {L} {MHZ(RES[('F', n, L)]['sEj']):.1f}" for n, L in OR))
pr('=== WERDYKTY ===')
for k, v in (('d', okd), ('s', oks), ('p', okp)): pr(f"H1079{k}: {'TAK' if v else 'NIE'}")
