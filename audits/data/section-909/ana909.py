# Audit 909: rules H909b, h, m, s, a + Ps report (pre-registered in prereg909.txt).  Per-run measures as ../section-908/ana908.py.
import os, glob, math, tarfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
KV = {'k05': 0.5, 'k10': 1.0, 'k20': 2.0}; KS = ('k05', 'k10', 'k20'); QS = (30, 100, 300)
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
def meas(nm, lines, k):
    h, c, st = load(lines); n_ = len(c['t']); r = dict(name=nm, k=k, st=st, ncyc=n_)
    if n_ >= 10:
        M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; k0 = int(0.8 * n_); a, b = int(0.7 * n_), int(0.9 * n_)
        Jp = c['J_tot'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / (2 * math.pi); Jt = c['J_tot'][k0:].mean(); Ek = c['EJ'][k0:].mean()
        r.update(mu=mu, M=M, C=h['C'], Jt=Jt, Lk=c['L'][k0:].mean(), Ek=Ek, D=Ek + mu / (2 * Jt * Jt), Rr=Rref(mu, M, h['C'], Jt, 0.5), dph=c['dtheta-2pi'][k0:].mean(),
                 dr=Jp[b:].mean() - Jp[a:k0].mean(), dL=c['L'][b:].mean() - c['L'][a:k0].mean(), Jr=c['Jr'][k0:].mean(), tend=c['t'][-1])
    return r
R = {}
for p in sorted(glob.glob(os.path.join(O, '*.txt'))):
    nm = os.path.basename(p)[:-4]; arm, sp, ch, ns, ls, qt, kt = nm.split('_'); R[(sp, ch, int(qt[1:]), kt)] = meas(nm, open(p), KV[kt])
pr(f"=== wszystkie biegi ({len(R)}) ===")
for key in sorted(R):
    r = R[key]
    if 'Ek' not in r: pr(f"  {r['name']:24s} za malo cykli ({r['ncyc']}) {r['st'] or ''}"); continue
    pr(f"  {r['name']:24s} J_tot-1 {r['Jt'] - 1:+.3e} dryf J {r['dr']:+.1e} dryf L {r['dL']:+.1e} L_k/L_imp {r['Lk'] / 0.5:.6f} J_r {r['Jr']:.6f} E_k {r['Ek']:.11f}"
       f" D {r['D']:+.5e} R_ref {r['Rr']:+.5e} dphi {r['dph']:+.5e} t_k {r['tend']:.0f} {r['st'] or ''}")
pr("=== H909b: Z q 300 = 908 bajtowo ===")
tf = tarfile.open(os.path.join(D, '..', 'section-908', 'runs', 'runs908.tar.xz')); okb = True
for kt in KS:
    nm = f"Q_H_Z_n1_L1_q300_{kt}.txt"; g = tf.extractfile('runs/' + nm).read() == open(os.path.join(O, nm), 'rb').read(); okb &= g; pr(f"  {kt}: {'IDENT' if g else 'ROZNE'}")
pr(f"H909b: {'TAK' if okb else 'NIE'}")
def held(r): return 'Ek' in r and not r['st'] and abs(r['Lk'] / 0.5 - 1) <= 1e-2 and abs(r['dL']) <= 1e-4 and abs(r['dr']) < 1e-6
def serq(sp, ch, q):
    rs = [R.get((sp, ch, q, kt)) for kt in KS]
    if any(r is None or 'Ek' not in r or r['st'] for r in rs): return None
    x = [r['k'] for r in rs]; R0 = np.polyfit(x, [r['D'] for r in rs], 1)[1]; P0 = np.polyfit(x, [r['dph'] for r in rs], 1)[1]
    return dict(rs=rs, R0=R0, P0=P0, Rr=np.mean([r['Rr'] for r in rs]), dS=dphiS(rs[0]['C'], 0.5), held=all(held(r) for r in rs))
CH = {'H': ('Z', 'F0', 'F1'), 'P': ('Z', 'pPs', 'oPs')}; res = {}
for sp in ('H', 'P'):
    pr(f"=== {'wodor' if sp == 'H' else 'Ps (tylko raport)'}: per q (kappa -> 0) i granica q -> 0 ===")
    for ch in CH[sp]:
        F = {q: serq(sp, ch, q) for q in QS}
        for q in QS:
            f = F[q]
            if f is None: pr(f"  {ch:3s} q {q:3d}: brak / STOP"); continue
            pr(f"  {ch:3s} q {q:3d}: trzymanie {'T' if f['held'] else 'N'} (L_k/L_imp {' / '.join('%.5f' % (r['Lk'] / 0.5) for r in f['rs'])}; dryf L {' / '.join('%+.1e' % r['dL'] for r in f['rs'])};"
               f" J_r {' / '.join('%.5f' % r['Jr'] for r in f['rs'])}) | R0/R_ref {f['R0'] / f['Rr']:.5f} | dphi0 {f['P0']:+.5e} dphi0/dphi_S {f['P0'] / f['dS']:+.5f}")
        if any(F[q] is None for q in QS): res[(sp, ch)] = None; pr(f"  {ch:3s} granica: brak"); continue
        sq = np.sqrt(QS); Rr = np.mean([F[q]['Rr'] for q in QS]); dS = F[30]['dS']
        R00 = np.polyfit(sq, [F[q]['R0'] for q in QS], 1)[1]; P00 = np.polyfit(sq, [F[q]['P0'] for q in QS], 1)[1]
        R0l = np.polyfit(QS, [F[q]['R0'] for q in QS], 1)[1]; P0l = np.polyfit(QS, [F[q]['P0'] for q in QS], 1)[1]
        dev = [abs(F[q]['P0'] - dS) for q in (300, 100, 30)]
        res[(sp, ch)] = dict(F=F, R00=R00, P00=P00, Rr=Rr, dS=dS, h=all(F[q]['held'] for q in QS), m=dev[0] > dev[1] > dev[2],
                             s=abs(R00 - Rr) <= 0.01 * abs(Rr), a=P00 > 0 and abs(P00 / dS - 1) <= 0.01)
        pr(f"  {ch:3s} granica sqrt(q): R00/R_ref {R00 / Rr:.5f}, dphi00/dphi_S {P00 / dS:+.5f}  |  granica q: R00/R_ref {R0l / Rr:.5f}, dphi00/dphi_S {P0l / dS:+.5f}"
           f"  |  |dphi0 - dphi_S| q 300 / 100 / 30: {dev[0]:.3e} / {dev[1]:.3e} / {dev[2]:.3e}")
for rule, key, lab in (('H909h', 'h', 'L trzymane przy q 30, 100, 300'), ('H909m', 'm', '|dphi0 - dphi_S| maleje z q'), ('H909s', 's', 'GLOWNA S: R00 w 1 %'),
                       ('H909a', 'a', 'GLOWNA A: dphi00 w 1 %, znak +')):
    per = {ch: (res[('H', ch)] is not None and res[('H', ch)][key]) for ch in CH['H']}
    pr(f"{rule} ({lab}): " + ', '.join(f"{ch} {'T' if v else 'N'}" for ch, v in per.items()) + f" -> {'TAK' if all(per.values()) else 'NIE'}")
