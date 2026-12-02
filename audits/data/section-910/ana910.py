# Audit 910: rules H910b, h, q, a, s + Ps report + lines (pre-registered in prereg910.txt).  Per-run measures as ../section-909/ana909.py, L_ref = L_imp.
import os, glob, math, tarfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
HA_MHZ, HA_EV = 6.579683920502e9, 27.211386245988; REF = {'H': 2466061413.187, 'P': 1233607216.4}   # Parthey 2011, Fee 1993
KV = {'k05': 0.5, 'k10': 1.0, 'k20': 2.0}; KS = ('k05', 'k10', 'k20'); QS = (10, 30, 100); ST = ((1, 1), (2, 1), (2, 3))
def load(lines):
    hdr = {}; rows = []; cols = None; stop = None
    for ln in lines:
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif ln.startswith('# STOP'): stop = ln.strip()[2:]
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows) if rows else np.zeros((0, len(cols))); return hdr, {c: q[:, i] for i, c in enumerate(cols)}, stop
def Rref(mu, M, C, J, L):
    al = 1 / C; N = J - L + math.sqrt(L * L - al * al); a = J * J / mu
    return mu * C * C * ((1 + al * al / (N * N)) ** -0.5 - 1) + mu / (2 * J * J) - 1 / (8 * M * C * C * a * a)
def dphiS(C, L): al = 1 / C; return 2 * math.pi * (L / math.sqrt(L * L - al * al) - 1)
def meas(nm, lines, n, Li, k):
    h, c, st = load(lines); n_ = len(c['t']); r = dict(name=nm, n=n, Li=Li, k=k, st=st, ncyc=n_)
    if n_ >= 10:
        M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; k0 = int(0.8 * n_); a, b = int(0.7 * n_), int(0.9 * n_)
        Jp = c['J_tot'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / (2 * math.pi); Jt = c['J_tot'][k0:].mean(); Ek = c['EJ'][k0:].mean()
        r.update(mu=mu, M=M, C=h['C'], Jt=Jt, Lk=c['L'][k0:].mean(), Ek=Ek, D=Ek + mu / (2 * Jt * Jt), Rr=Rref(mu, M, h['C'], Jt, Li), dph=c['dtheta-2pi'][k0:].mean(),
                 dr=Jp[b:].mean() - Jp[a:k0].mean(), dL=c['L'][b:].mean() - c['L'][a:k0].mean(), Jr=c['Jr'][k0:].mean(), tend=c['t'][-1])
    return r
R = {}
for p in sorted(glob.glob(os.path.join(O, '*.txt'))):
    nm = os.path.basename(p)[:-4]; arm, sp, ch, ns, ls, qt, kt = nm.split('_')
    R[(sp, ch, int(ns[1:]), int(ls[1:]), int(qt[1:]), kt)] = meas(nm, open(p), int(ns[1:]), int(ls[1:]) / 2, KV[kt])
pr(f"=== wszystkie biegi ({len(R)}) ===")
for key in sorted(R):
    r = R[key]
    if 'Ek' not in r: pr(f"  {r['name']:24s} za malo cykli ({r['ncyc']}) {r['st'] or ''}"); continue
    pr(f"  {r['name']:24s} J_tot-n {r['Jt'] - r['n']:+.3e} dryf J {r['dr']:+.1e} dryf L {r['dL']:+.1e} L_k/L_imp {r['Lk'] / r['Li']:.6f} J_r {r['Jr']:.6f} E_k {r['Ek']:.11f}"
       f" D {r['D']:+.5e} R_ref {r['Rr']:+.5e} dphi {r['dph']:+.5e} t_k {r['tend']:.0f} {r['st'] or ''}")
pr("=== H910b: wodor Z (1, 1/2) q 30, 100 = 909 bajtowo ===")
tf = tarfile.open(os.path.join(D, '..', 'section-909', 'runs', 'runs909.tar.xz')); okb = True
for q in (30, 100):
    for kt in KS:
        nm = f"Q_H_Z_n1_L1_q{q}_{kt}.txt"; g = tf.extractfile('runs/' + nm).read() == open(os.path.join(O, nm), 'rb').read(); okb &= g; pr(f"  q {q} {kt}: {'IDENT' if g else 'ROZNE'}")
pr(f"H910b: {'TAK' if okb else 'NIE'}")
def held(r): return 'Ek' in r and not r['st'] and abs(r['Lk'] / r['Li'] - 1) <= 1e-2 and abs(r['dL']) <= 1e-4 and abs(r['dr']) < 1e-6
def serq(sp, ch, n, l2, q):
    rs = [R.get((sp, ch, n, l2, q, kt)) for kt in KS]
    if any(r is None or 'Ek' not in r or r['st'] for r in rs): return None
    x = [r['k'] for r in rs]
    return dict(rs=rs, R0=np.polyfit(x, [r['D'] for r in rs], 1)[1], P0=np.polyfit(x, [r['dph'] for r in rs], 1)[1], E0=np.polyfit(x, [r['Ek'] for r in rs], 1)[1],
                Rr=np.mean([r['Rr'] for r in rs]), dS=dphiS(rs[0]['C'], l2 / 2), held=all(held(r) for r in rs))
CH = {'H': ('Z', 'F0', 'F1'), 'P': ('pPs', 'oPs')}; RES = {}
for sp in ('H', 'P'):
    pr(f"=== {'wodor' if sp == 'H' else 'Ps (tylko raport)'}: per q (kappa -> 0) i granica liniowa q -> 0 ===")
    for ch in CH[sp]:
        for n, l2 in ST:
            F = {q: serq(sp, ch, n, l2, q) for q in QS}; lab = f"{ch:3s} ({n}, {l2}/2)"
            for q in QS:
                f = F[q]
                if f is None: pr(f"  {lab} q {q:3d}: brak / STOP"); continue
                pr(f"  {lab} q {q:3d}: trzymanie {'T' if f['held'] else 'N'} (L_k/L_imp {' / '.join('%.5f' % (r['Lk'] / r['Li']) for r in f['rs'])}; dryf L {' / '.join('%+.1e' % r['dL'] for r in f['rs'])};"
                   f" dryf J {' / '.join('%+.1e' % r['dr'] for r in f['rs'])}; J_r {' / '.join('%.5f' % r['Jr'] for r in f['rs'])}) | R0/R_ref {f['R0'] / f['Rr']:.5f} | dphi0/dphi_S {f['P0'] / f['dS']:+.5f}"
                   f" | (dphi0 - dphi_S)/q {(f['P0'] - f['dS']) / q:+.3e} | E0 {f['E0']:.11f}")
            if any(F[q] is None for q in QS): RES[(sp, ch, n, l2)] = None; pr(f"  {lab} granica: brak"); continue
            Rr = np.mean([F[q]['Rr'] for q in QS]); dS = F[10]['dS']
            R00 = np.polyfit(QS, [F[q]['R0'] for q in QS], 1)[1]; P00 = np.polyfit(QS, [F[q]['P0'] for q in QS], 1)[1]; E00 = np.polyfit(QS, [F[q]['E0'] for q in QS], 1)[1]
            sl = [abs(F[q]['P0'] - dS) / q for q in QS]
            RES[(sp, ch, n, l2)] = dict(R00=R00, P00=P00, E00=E00, Rr=Rr, dS=dS, h=all(F[q]['held'] for q in QS), lin=max(sl) / min(sl) <= 1.3 if min(sl) > 0 else False,
                                        s=abs(R00 - Rr) <= 0.01 * abs(Rr), a=P00 > 0 and abs(P00 / dS - 1) <= 0.01, slr=max(sl) / min(sl) if min(sl) > 0 else float('inf'),
                                        ok=all(F[q]['held'] for q in QS))
            g = RES[(sp, ch, n, l2)]
            pr(f"  {lab} granica: R00/R_ref {R00 / Rr:.5f} {'T' if g['s'] else 'N'} (R00 - R_ref {(R00 - Rr) * HA_EV * 1e6:+.3f} ueV) | dphi00/dphi_S {P00 / dS:+.5f} {'T' if g['a'] else 'N'}"
               f" | liniowosc max/min {g['slr']:.3f} {'T' if g['lin'] else 'N'} | E00 {E00:.11f}")
for rule, key, lab in (('H910h', 'h', 'L trzymane'), ('H910q', 'lin', 'liniowosc w q'), ('H910a', 'a', 'GLOWNA A: precesja w 1 %'), ('H910s', 's', 'GLOWNA S: energia w 1 %')):
    per = {ch: all(RES[('H', ch, n, l2)] is not None and RES[('H', ch, n, l2)][key] for n, l2 in ST) for ch in CH['H']}
    pr(f"{rule} ({lab}): " + ', '.join(f"{ch} {'T' if v else 'N'}" for ch, v in per.items()) + f" -> {'TAK' if all(per.values()) else 'NIE'}")
pr("=== LINIE (E00: kappa -> 0, q -> 0 liniowo) ===")
for sp in ('H', 'P'):
    fs = {}
    for ch in CH[sp]:
        a, b, c = RES.get((sp, ch, 1, 1)), RES.get((sp, ch, 2, 1)), RES.get((sp, ch, 2, 3))
        if a and b:
            dE = b['E00'] - a['E00']; f = dE * HA_MHZ; dev = f - REF[sp]; fs[ch] = f
            pr(f"  {sp} {ch:3s} (1, 1/2) -> (2, 1/2): {f:,.1f} MHz = {2.99792458e11 / f:.4f} nm = {dE * HA_EV:.6f} eV; wobec pomiaru {dev:+,.1f} MHz = {dev / REF[sp]:+.2e} = {dev / HA_MHZ * HA_EV * 1e6:+.2f} ueV"
               f"  [trzymanie: {'T' if a['ok'] and b['ok'] else 'N'}]")
        if b and c:
            d = (c['E00'] - b['E00']) * HA_MHZ
            pr(f"  {sp} {ch:3s} (2, 3/2) - (2, 1/2): {d:+,.2f} MHz = {d / HA_MHZ * HA_EV * 1e6:+.3f} ueV = {d / HA_MHZ * HA_EV:+.4e} eV"
               + (f"; wobec 2P3/2 - 2P1/2 (10 969,045 MHz) {d - 10969.045:+,.2f} MHz = {(d - 10969.045) / HA_MHZ * HA_EV * 1e6:+.3f} ueV" if sp == 'H' else '') + f"  [trzymanie: {'T' if b['ok'] and c['ok'] else 'N'}]")
    if sp == 'H' and 'F0' in fs and 'F1' in fs: d = fs['F1'] - fs['F0']; pr(f"  wodor F=1 - F=0: {d:+.1f} MHz = {d / HA_MHZ * HA_EV * 1e6:+.3f} ueV (pomiar -1242,85 MHz)")
    if sp == 'P' and 'pPs' in fs and 'oPs' in fs: d = fs['oPs'] - fs['pPs']; pr(f"  Ps o-Ps - p-Ps: {d:+.1f} MHz = {d / HA_MHZ * HA_EV * 1e6:+.3f} ueV")
