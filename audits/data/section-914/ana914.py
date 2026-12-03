# Audit 914: rules H914b, f, n, l, x, c + report S, drifts, Ps (pre-registered in prereg914.txt).  Functions load, Rref, HA_* from ../section-911/ana911.py.
import os, glob, math, tarfile, numpy as np
D914 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D914, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D914; __file__ = os.path.join(D, 'ana914.py')
O = os.path.join(D, 'out', 'runs'); M2E = HA_EV * 1e6; ST = ((1, 1), (2, 1), (2, 3)); VARS = ('b', 'L', 'S', 'X', 'H', 'C')
CHS = {'H': ('Z', 'F0', 'F1'), 'P': ('pPs', 'oPs')}
def m914(p):
    h, c, st = load(open(p)); n_ = len(c['t']); r = dict(st=st, ncyc=n_)
    if n_ < 10: return r
    M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; k0 = int(0.8 * n_); a, b = int(0.7 * n_), int(0.9 * n_); dr = lambda x: x[b:].mean() - x[a:k0].mean()
    Dv = c['EJ'] + mu / (2 * c['J_tot'] ** 2); J = c['J_tot'][k0:].mean(); L = c['L'][k0:].mean(); E = c['EJ'][k0:].mean(); Dk = E + mu / (2 * J * J); R = Rref(mu, M, h['C'], J, L)
    r.update(C=h['C'], J=J, L=L, E=E, D=Dk, R=R, r=Dk / R - 1, d=(Dk - R) * M2E, dJ=dr(c['J_tot']), dL=dr(c['L']), dD=dr(Dv) * M2E, tend=c['t'][-1])
    return r
F = {}
for p in sorted(glob.glob(os.path.join(O, '*.txt'))):
    nm = os.path.basename(p)[:-4]; _, v, sp, ch, ns, ls = nm.split('_'); F[(v, sp, ch, int(ns[1:]), int(ls[1:]))] = dict(name=nm, **m914(p))
pr(f"=== biegi ({len(F)}) ===")
for k in sorted(F):
    r = F[k]
    if 'D' not in r: pr(f"  {r['name']:18s} za malo cykli ({r['ncyc']}) {r['st'] or ''}"); continue
    pr(f"  {r['name']:18s} C {r['C']:.0f} J {r['J']:.9f} L {r['L']:.9f} E {r['E']:.12f} D {r['D']:+.6e} R_ref {r['R']:+.6e} D/R_ref {1 + r['r']:.5f} delta {r['d']:+.3f} ueV"
       f" | dryf J {r['dJ']:+.1e} L {r['dL']:+.1e} D {r['dD']:+.3f} ueV t_k {r['tend']:.0f} {r['st'] or ''}")
ok = lambda *ks: all(k in F and 'D' in F[k] and not F[k]['st'] for k in ks)
pr("=== H914b: baza TEND 3e4 = poczatek plikow 913 q 0 (wiersze bez '#') ===")
tf = tarfile.open(os.path.join(D, '..', 'section-913', 'runs', 'runs913.tar.xz')); AR = {'H': {'Z': 'Q', 'F0': 'F', 'F1': 'F'}, 'P': {'pPs': 'P', 'oPs': 'P'}}; nb = 0; tot = 0
for sp in CHS:
    for ch in CHS[sp]:
        for n, l2 in ST:
            a = [x for x in tf.extractfile(f"runs/{AR[sp][ch]}_{sp}_{ch}_n{n}_L{l2}_q0_k00.txt").read().decode().splitlines() if not x.startswith('#')]
            b = [x for x in open(os.path.join(O, f"V_b_{sp}_{ch}_n{n}_L{l2}.txt")).read().splitlines() if not x.startswith('#')]
            g = len(b) > 0 and a[:len(b)] == b; nb += g; tot += 1; pr(f"  {sp} {ch} ({n}, {l2}/2): {len(b)} wierszy {'IDENT' if g else 'ROZNE'}")
pr(f"H914b: {'TAK' if nb == tot == 15 else 'NIE'} ({nb} / {tot})")
pr("=== H914f: F=0, F=1 = Z (o-Ps = p-Ps) poza Phi1, Phi2 ===")
def cyc(v, sp, ch, n, l2):
    rows = [x.split() for x in open(os.path.join(O, f"V_{v}_{sp}_{ch}_n{n}_L{l2}.txt")).read().splitlines() if not x.startswith('#') and x.strip()]
    return [x[:7] + x[9:] for x in rows]   # drop Phi1, Phi2 (columns 8, 9)
okf = {'F0': True, 'F1': True, 'oPs': True}
for v in VARS:
    for n, l2 in ST:
        z = cyc(v, 'H', 'Z', n, l2); pp = cyc(v, 'P', 'pPs', n, l2)
        for ch, ref, sp in (('F0', z, 'H'), ('F1', z, 'H'), ('oPs', pp, 'P')):
            g = cyc(v, sp, ch, n, l2) == ref; okf[ch] &= g
            if not g: pr(f"  {v} {ch} ({n}, {l2}/2): ROZNE")
pr(f"H914f: F0 {'T' if okf['F0'] else 'N'}, F1 {'T' if okf['F1'] else 'N'} -> {'TAK' if okf['F0'] and okf['F1'] else 'NIE'}   (Ps: o-Ps = p-Ps {'T' if okf['oPs'] else 'N'})")
res = {}
for sp in ('H', 'P'):
    pr(f"=== {'wodor' if sp == 'H' else 'Ps (tylko raport)'}: delta = D - R_ref (ueV) i r = D / R_ref - 1 w wariantach ===")
    for ch in CHS[sp]:
        g = dict(n=True, l=True, x=True, c=True)
        for n, l2 in ST:
            lab = f"{ch:3s} ({n}, {l2}/2)"; ks = {v: (v, sp, ch, n, l2) for v in VARS}
            if not ok(*ks.values()): pr(f"  {lab}: brak / STOP w " + ', '.join(f"{v} ({F.get(k, {}).get('st')})" for v, k in ks.items() if not ok(k))); g = {k: False for k in g}; continue
            f = {v: F[k] for v, k in ks.items()}; db = f['b']['d']
            gn = abs(f['H']['d'] - db) <= 0.1; gl = abs(f['L']['r']) <= 1e-3; p = math.log2(f['b']['r'] / f['C']['r']) if f['b']['r'] / f['C']['r'] > 0 else float('nan')
            gx = abs(f['X']['d'] - db) <= 0.1 * abs(db); gc = abs(p - 1) <= 0.3
            g['n'] &= gn; g['l'] &= gl
            if l2 == 1: g['x'] &= gx; g['c'] &= gc
            pr(f"  {lab}: " + ' | '.join(f"{v} {f[v]['d']:+.3f} ({f[v]['r']:+.2e})" for v in VARS))
            pr(f"  {lab}: roznice wobec b: " + ', '.join(f"{v} {f[v]['d'] - db:+.3f}" for v in VARS[1:]) + f" ueV | n {'T' if gn else 'N'} l {'T' if gl else 'N'}"
               + (f" x {'T' if gx else 'N'} c p {p:.3f} {'T' if gc else 'N'}" if l2 == 1 else f" (p {p:.3f})")
               + " | dryf D " + ', '.join(f"{v} {f[v]['dD']:+.3f}" for v in VARS) + " ueV | dryf J " + ', '.join(f"{v} {f[v]['dJ']:+.0e}" for v in VARS))
        res[(sp, ch)] = g
for rule, k in (('H914n', 'n'), ('H914l', 'l'), ('H914x', 'x'), ('H914c', 'c')):
    pr(f"{rule}: " + ', '.join(f"{ch} {'T' if res[('H', ch)][k] else 'N'}" for ch in CHS['H']) + f" -> {'TAK' if all(res[('H', ch)][k] for ch in CHS['H']) else 'NIE'}"
       + "   (Ps: " + ', '.join(f"{ch} {'T' if res[('P', ch)][k] else 'N'}" for ch in CHS['P']) + ")")
