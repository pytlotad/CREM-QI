# Audit 913: rules H913e, j, q, p, r + Ps report (pre-registered in prereg913.txt).  Free runs (KAPPA 0) from out/runs; locked limits from
# ../section-910 and ../section-911 archives (kappa intercepts per q of E_k, J_phi, dphi; windows as ana910.py).
import os, glob, math, tarfile, numpy as np
D913 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D913, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D913; __file__ = os.path.join(D, 'ana913.py')   # load, Rref, dphiS, HA_*, QS, CH, ARM
O = os.path.join(D, 'out', 'runs'); QF = (0, 10, 30, 100); ST = ((1, 1, 910), (2, 1, 911), (2, 3, 910)); M2E = HA_EV * 1e6
def m913(lines, n, l2):
    h, c, st = load(lines); n_ = len(c['t']); r = dict(st=st, ncyc=n_, n=n, Li=l2 / 2)
    if n_ < 10: return r
    M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; k0 = int(0.8 * n_); a, b = int(0.7 * n_), int(0.9 * n_)
    Jp = c['J_tot'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / (2 * math.pi); dt = np.diff(c['t']); T = dt[k0 - 1:].mean()
    dr = lambda x: x[b:].mean() - x[a:k0].mean()
    r.update(mu=mu, M=M, C=h['C'], Jt=c['J_tot'][k0:].mean(), Jp=Jp[k0:].mean(), Jr=c['Jr'][k0:].mean(), L=c['L'][k0:].mean(), E=c['EJ'][k0:].mean(),
             T=T, om=2 * math.pi / T, rate=2 * math.pi * c['J_tot'][k0:].mean() / T, dph=c['dtheta-2pi'][k0:].mean(),
             dJ=dr(Jp), dL=dr(c['L']), dJr=dr(c['Jr']), dE=dr(c['EJ']), tend=c['t'][-1])
    return r
F = {}
for p in sorted(glob.glob(os.path.join(O, '*.txt'))):
    nm = os.path.basename(p)[:-4]; arm, sp, ch, ns, ls, qt, kt = nm.split('_'); F[(sp, ch, int(ns[1:]), int(ls[1:]), int(qt[1:]))] = dict(name=nm, **m913(open(p), int(ns[1:]), int(ls[1:])))
pr(f"=== biegi swobodne KAPPA 0 ({len(F)}) ===")
for k in sorted(F):
    r = F[k]
    if 'E' not in r: pr(f"  {r['name']:22s} za malo cykli ({r['ncyc']}) {r['st'] or ''}"); continue
    pr(f"  {r['name']:22s} J_tot {r['Jt']:.9f} J_phi {r['Jp']:.9f} J_r {r['Jr']:.9f} L {r['L']:.9f} J_r+L-J_tot {r['Jr'] + r['L'] - r['Jt']:+.2e} E {r['E']:.12f} T {r['T']:.6f}"
       f" omega {r['om']:.9f} tempo {r['rate']:.9f} dphi {r['dph']:+.4e} | dryf J {r['dJ']:+.1e} L {r['dL']:+.1e} J_r {r['dJr']:+.1e} E {r['dE']:+.1e} t_k {r['tend']:.0f} {r['st'] or ''}")
TF = {910: tarfile.open(os.path.join(D, '..', 'section-910', 'runs', 'runs910.tar.xz')), 911: tarfile.open(os.path.join(D, '..', 'section-911', 'runs', 'runs911.tar.xz'))}
KT = {910: (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)), 911: (('k20', 2.0), ('k40', 4.0), ('k80', 8.0))}
LK = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        for n, l2, au in ST:
            for q in QS:
                rs = [m913(TF[au].extractfile(f"runs/{ARM[ch]}_{sp}_{ch}_n{n}_L{l2}_q{q}_{kt}.txt").readlines(), n, l2) for kt, _ in KT[au]]; x = [v for _, v in KT[au]]
                LK[(sp, ch, n, l2, q)] = dict(E0=np.polyfit(x, [r['E'] for r in rs], 1)[1], J0=np.polyfit(x, [r['Jp'] for r in rs], 1)[1], P0=np.polyfit(x, [r['dph'] for r in rs], 1)[1])
res = {}
for sp in ('H', 'P'):
    pr(f"=== {'wodor' if sp == 'H' else 'Ps (tylko raport)'}: skok S = E0 - E_swob wobec P = omega (J0 - J_swob); zegar; precesja ===")
    for ch in CH[sp]:
        ok = dict(e=True, j=True, q=True, p=True)
        for n, l2, au in ST:
            f0 = F.get((sp, ch, n, l2, 0)); lab = f"{ch:3s} ({n}, {l2}/2)"
            if f0 is None or 'E' not in f0 or f0['st']: pr(f"  {lab}: q 0 brak / STOP"); ok = {k: False for k in ok}; continue
            sl = []; dS = dphiS(f0['C'], l2 / 2)
            for q in QS:
                f = F.get((sp, ch, n, l2, q)); g = LK[(sp, ch, n, l2, q)]
                if f is None or 'E' not in f or f['st']: pr(f"  {lab} q {q:3d}: brak / STOP"); ok = {k: False for k in ok}; continue
                S = g['E0'] - f['E']; P = f['om'] * (g['J0'] - f['Jp']); ra = S / P if P != 0 else float('inf')
                ge = abs(f['E'] - f0['E']) <= 1e-8 and abs(f['dE']) <= 1e-8 and abs(f0['dE']) <= 1e-8; gj = 0.9 <= ra <= 1.1
                gp = abs(f['dph'] - g['P0']) <= 0.1 * abs(g['P0'] - dS); ok['e'] &= ge; ok['j'] &= gj; ok['p'] &= gp; sl.append(abs(f['Jp'] - f0['Jp']) / q)
                pr(f"  {lab} q {q:3d}: S {S:+.4e} Ha ({S * M2E:+.3f} ueV) P {P:+.4e} S/P {ra:.4f} {'T' if gj else 'N'} | J0 - J_swob {g['J0'] - f['Jp']:+.3e}, zegar J_swob(q) - J_swob(0)"
                   f" {f['Jp'] - f0['Jp']:+.3e} (J_r {f['Jr'] - f0['Jr']:+.3e}, L {f['L'] - f0['L']:+.3e}), tempo {f['rate'] - f0['rate']:+.3e} | E_swob - E(q 0) {f['E'] - f0['E']:+.1e}"
                   f" dryf E {f['dE']:+.1e} {'T' if ge else 'N'} | dphi_swob {f['dph']:+.4e} dphi0 {g['P0']:+.4e} {'T' if gp else 'N'}")
            if len(sl) == 3: ok['q'] &= max(sl) / min(sl) <= 1.3 if min(sl) > 0 else False; pr(f"  {lab}: liniowosc zegara max/min {max(sl) / min(sl):.3f}")
            Rr = Rref(f0['mu'], f0['M'], f0['C'], f0['Jp'], f0['L']); Dq = f0['E'] + f0['mu'] / (2 * f0['Jp'] ** 2); Rt = Rref(f0['mu'], f0['M'], f0['C'], f0['Jt'], f0['L']); Dt = f0['E'] + f0['mu'] / (2 * f0['Jt'] ** 2)
            gr = abs(Dq / Rr - 1) <= 1e-3; res[(sp, ch, n, l2)] = gr
            pr(f"  {lab} q 0 (swobodna): J_phi {f0['Jp']:.9f} J_r {f0['Jr']:.9f} L {f0['L']:.9f} E {f0['E']:.12f} | D {Dq:+.5e} R_ref(J_phi, L) {Rr:+.5e} D/R_ref {Dq / Rr:.5f} {'T' if gr else 'N'}"
               f" (D - R_ref {(Dq - Rr) * M2E:+.3f} ueV) | z J_tot: D/R_ref {Dt / Rt:.5f} | dryf J {f0['dJ']:+.1e} L {f0['dL']:+.1e}")
        res[(sp, ch)] = ok
for rule, k in (('H913e', 'e'), ('H913j', 'j'), ('H913q', 'q'), ('H913p', 'p')):
    pr(f"{rule}: " + ', '.join(f"{ch} {'T' if res[('H', ch)][k] else 'N'}" for ch in CH['H']) + f" -> {'TAK' if all(res[('H', ch)][k] for ch in CH['H']) else 'NIE'}"
       + "   (Ps: " + ', '.join(f"{ch} {'T' if res[('P', ch)][k] else 'N'}" for ch in CH['P']) + ")")
per = {ch: all(res.get(('H', ch, n, l2), False) for n, l2, _ in ST) for ch in CH['H']}
pr("H913r: " + ', '.join(f"{ch} {'T' if v else 'N'}" for ch, v in per.items()) + f" -> {'TAK' if all(per.values()) else 'NIE'}")
