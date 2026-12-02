# Audit 911: rules H911b, h, q, a, s, l + Ps report + lines (pre-registered in prereg911.txt).  Per-run measures as ../section-910/ana910.py.
# (1, 1/2) limits R00 recomputed from ../section-910/runs/runs910.tar.xz (k 0,5 / 1 / 2) exactly as ana910.py.
import os, glob, math, tarfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
HA_MHZ, HA_EV = 6.579683920502e9, 27.211386245988; REF = {'H': 2466061413.187, 'P': 1233607216.4}   # Parthey 2011, Fee 1993
QS = (10, 30, 100); CH = {'H': ('Z', 'F0', 'F1'), 'P': ('pPs', 'oPs')}; ARM = {'Z': 'Q', 'F0': 'F', 'F1': 'F', 'pPs': 'P', 'oPs': 'P'}
def load(lines):
    hdr = {}; rows = []; cols = None; stop = None
    for ln in lines:
        if isinstance(ln, bytes): ln = ln.decode()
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
def held(r): return 'Ek' in r and not r['st'] and abs(r['Lk'] / r['Li'] - 1) <= 1e-2 and abs(r['dL']) <= 1e-4 and abs(r['dr']) < 1e-6
def serq(rs):
    if any(r is None or 'Ek' not in r or r['st'] for r in rs): return None
    x = [r['k'] for r in rs]
    return dict(rs=rs, R0=np.polyfit(x, [r['D'] for r in rs], 1)[1], P0=np.polyfit(x, [r['dph'] for r in rs], 1)[1], E0=np.polyfit(x, [r['Ek'] for r in rs], 1)[1],
                R0q=np.polyfit(x, [r['D'] for r in rs], 2)[2], P0q=np.polyfit(x, [r['dph'] for r in rs], 2)[2],
                Rr=np.mean([r['Rr'] for r in rs]), dS=dphiS(rs[0]['C'], rs[0]['Li']), held=all(held(r) for r in rs))
def lim(F, key): return np.polyfit(QS, [F[q][key] for q in QS], 1)[1]
# --- 911 runs: state (2, 1/2), k 2 / 4 / 8
KV = {'k20': 2.0, 'k40': 4.0, 'k80': 8.0}; R = {}
for p in sorted(glob.glob(os.path.join(O, '*.txt'))):
    nm = os.path.basename(p)[:-4]; arm, sp, ch, ns, ls, qt, kt = nm.split('_'); R[(sp, ch, int(qt[1:]), kt)] = meas(nm, open(p), int(ns[1:]), int(ls[1:]) / 2, KV[kt])
pr(f"=== wszystkie biegi ({len(R)}) ===")
for key in sorted(R):
    r = R[key]
    if 'Ek' not in r: pr(f"  {r['name']:24s} za malo cykli ({r['ncyc']}) {r['st'] or ''}"); continue
    pr(f"  {r['name']:24s} {'T' if held(r) else 'N'} J_tot-n {r['Jt'] - r['n']:+.3e} dryf J {r['dr']:+.1e} dryf L {r['dL']:+.1e} L_k/L_imp {r['Lk'] / r['Li']:.6f} J_r {r['Jr']:.6f}"
       f" E_k {r['Ek']:.11f} D {r['D']:+.5e} D/R_ref {r['D'] / r['Rr']:.5f} dphi {r['dph']:+.5e} t_k {r['tend']:.0f} {r['st'] or ''}")
pr("=== H911b: biegi k 2 = 910 bajtowo ===")
tf = tarfile.open(os.path.join(D, '..', 'section-910', 'runs', 'runs910.tar.xz')); okb = True; nb = 0
for sp in ('H', 'P'):
    for ch in CH[sp]:
        for q in QS:
            nm = f"{ARM[ch]}_{sp}_{ch}_n2_L1_q{q}_k20.txt"; g = tf.extractfile('runs/' + nm).read() == open(os.path.join(O, nm), 'rb').read(); okb &= g; nb += g
            pr(f"  {nm}: {'IDENT' if g else 'ROZNE'}")
pr(f"H911b: {'TAK' if okb else 'NIE'} ({nb} / 15)")
# --- (1, 1/2) limits from 910 archive
R1 = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        F = {}
        for q in QS:
            F[q] = serq([meas(kt, tf.extractfile(f"runs/{ARM[ch]}_{sp}_{ch}_n1_L1_q{q}_{kt}.txt").readlines(), 1, 0.5, v) for kt, v in (('k05', 0.5), ('k10', 1.0), ('k20', 2.0))])
        R1[(sp, ch)] = dict(R00=lim(F, 'R0'), E00=lim(F, 'E0'), Rr=np.mean([F[q]['Rr'] for q in QS]), mu=F[10]['rs'][0]['mu'], M=F[10]['rs'][0]['M'], C=F[10]['rs'][0]['C'])
        pr(f"  (1, 1/2) z 910 {sp} {ch:3s}: R00/R_ref {R1[(sp, ch)]['R00'] / R1[(sp, ch)]['Rr']:.5f} (R00 - R_ref {(R1[(sp, ch)]['R00'] - R1[(sp, ch)]['Rr']) * HA_EV * 1e6:+.3f} ueV) E00 {R1[(sp, ch)]['E00']:.11f}")
# --- (2, 1/2) per q and limits
RES = {}
for sp in ('H', 'P'):
    pr(f"=== {'wodor' if sp == 'H' else 'Ps (tylko raport)'} (2, 1/2): per q (kappa -> 0 po k 2 / 4 / 8) i granica liniowa q -> 0 ===")
    for ch in CH[sp]:
        F = {q: serq([R.get((sp, ch, q, kt)) for kt in KV]) for q in QS}
        for q in QS:
            f = F[q]
            if f is None: pr(f"  {ch:3s} q {q:3d}: brak / STOP"); continue
            pr(f"  {ch:3s} q {q:3d}: trzymanie {'T' if f['held'] else 'N'} (L_k/L_imp {' / '.join('%.5f' % (r['Lk'] / r['Li']) for r in f['rs'])}; dryf L {' / '.join('%+.1e' % r['dL'] for r in f['rs'])};"
               f" dryf J {' / '.join('%+.1e' % r['dr'] for r in f['rs'])}; J_tot {' / '.join('%.6f' % r['Jt'] for r in f['rs'])}) | R0/R_ref {f['R0'] / f['Rr']:.5f} (parabola {f['R0q'] / f['Rr']:.5f})"
               f" | dphi0/dphi_S {f['P0'] / f['dS']:+.5f} (parabola {f['P0q'] / f['dS']:+.5f}) | (dphi0 - dphi_S)/q {(f['P0'] - f['dS']) / q:+.3e} | E0 {f['E0']:.11f}")
        if any(F[q] is None for q in QS): RES[(sp, ch)] = None; pr(f"  {ch:3s} granica: brak"); continue
        Rr = np.mean([F[q]['Rr'] for q in QS]); dS = F[10]['dS']; R00, P00, E00 = lim(F, 'R0'), lim(F, 'P0'), lim(F, 'E0'); sl = [abs(F[q]['P0'] - dS) / q for q in QS]
        g = RES[(sp, ch)] = dict(R00=R00, P00=P00, E00=E00, Rr=Rr, dS=dS, h=all(F[q]['held'] for q in QS), slr=max(sl) / min(sl) if min(sl) > 0 else float('inf'),
                                 s=abs(R00 - Rr) <= 0.01 * abs(Rr), a=P00 > 0 and abs(P00 / dS - 1) <= 0.01)
        g['lin'] = g['slr'] <= 1.3
        pr(f"  {ch:3s} granica: R00/R_ref {R00 / Rr:.5f} {'T' if g['s'] else 'N'} (R00 - R_ref {(R00 - Rr) * HA_EV * 1e6:+.3f} ueV, R_ref {Rr * HA_EV * 1e6:+.3f} ueV) | dphi00/dphi_S {P00 / dS:+.5f}"
           f" {'T' if g['a'] else 'N'} | liniowosc max/min {g['slr']:.3f} {'T' if g['lin'] else 'N'} | E00 {E00:.11f} | granice parabola w k: R00/R_ref {lim(F, 'R0q') / Rr:.5f}, dphi00/dphi_S {lim(F, 'P0q') / dS:+.5f}")
# --- lines
pr("=== LINIE: 1S-2S z D (glowna) i z E00 ===")
okl = {}; fD = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        g, a = RES.get((sp, ch)), R1[(sp, ch)]
        if g is None: okl[ch] = False; pr(f"  {sp} {ch}: brak"); continue
        mu = a['mu']; dE = (-mu / 8 + g['R00']) - (-mu / 2 + a['R00']); f = dE * HA_MHZ; dev = f - REF[sp]; fD[(sp, ch)] = f
        dEr = (-mu / 8 + Rref(mu, a['M'], a['C'], 2.0, 0.5)) - (-mu / 2 + Rref(mu, a['M'], a['C'], 1.0, 0.5)); fr = dEr * HA_MHZ
        if sp == 'H': okl[ch] = abs(dev) <= 1e-5 * REF[sp]
        pr(f"  {sp} {ch:3s} z D: {f:,.1f} MHz = {2.99792458e11 / f:.6f} nm = {dE * HA_EV:.7f} eV; wobec pomiaru {dev:+,.1f} MHz = {dev / REF[sp]:+.3e} = {dev / HA_MHZ * HA_EV * 1e6:+.3f} ueV"
           + (f" {'T' if okl[ch] else 'N'}" if sp == 'H' else '') + f" | f_D - f_ref {f - fr:+,.1f} MHz = {(f - fr) / HA_MHZ * HA_EV * 1e6:+.3f} ueV (f_ref {fr:,.1f} MHz, ref - pomiar {fr - REF[sp]:+,.1f} MHz)"
           + f" [trzymanie (2, 1/2): {'T' if g['h'] else 'N'}]")
        dE2 = g['E00'] - a['E00']; f2 = dE2 * HA_MHZ
        pr(f"      z E00: {f2:,.1f} MHz = {2.99792458e11 / f2:.4f} nm = {dE2 * HA_EV:.6f} eV; wobec pomiaru {f2 - REF[sp]:+,.1f} MHz = {(f2 - REF[sp]) / REF[sp]:+.2e}")
d = fD[('H', 'F1')] - fD[('H', 'F0')]; pr(f"  wodor F=1 - F=0 (z D): {d:+.1f} MHz = {d / HA_MHZ * HA_EV * 1e6:+.4f} ueV (pomiar -1242,85 MHz)")
d = fD[('P', 'oPs')] - fD[('P', 'pPs')]; pr(f"  Ps o-Ps - p-Ps (z D): {d:+.1f} MHz = {d / HA_MHZ * HA_EV * 1e6:+.4f} ueV")
pr("=== WERDYKTY (wodor) ===")
for rule, key, lab in (('H911h', 'h', 'L trzymane'), ('H911q', 'lin', 'liniowosc w q'), ('H911a', 'a', 'GLOWNA A: precesja w 1 %'), ('H911s', 's', 'GLOWNA S: energia w 1 %')):
    per = {ch: RES[('H', ch)] is not None and RES[('H', ch)][key] for ch in CH['H']}
    pr(f"{rule} ({lab}): " + ', '.join(f"{ch} {'T' if v else 'N'}" for ch, v in per.items()) + f" -> {'TAK' if all(per.values()) else 'NIE'}")
pr(f"H911l (linia 1S-2S z D w 1e-5): " + ', '.join(f"{ch} {'T' if okl[ch] else 'N'}" for ch in CH['H']) + f" -> {'TAK' if all(okl[ch] for ch in CH['H']) else 'NIE'}")
