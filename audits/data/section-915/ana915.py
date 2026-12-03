# Audit 915: rules H915b, f, e, z, l, m + report (pre-registered in prereg915.txt).  Functions load, Rref, HA_* from ../section-911/ana911.py.
import os, glob, math, tarfile, numpy as np
D915 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D915, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D915; __file__ = os.path.join(D, 'ana915.py')
O = os.path.join(D, 'out', 'runs'); M2E = HA_EV * 1e6; U2M = HA_MHZ / M2E; ST = ((1, 1), (2, 1), (2, 3)); VARS = ('b', 'H', 'L')
CHS = {'H': ('Z', 'F0', 'F1'), 'P': ('pPs', 'oPs')}
D914Z = {(1, 1): 0.088, (2, 1): 0.193, (2, 3): -0.051}   # 914 POST HOC (a): delta(H -> 0), hydrogen
ENG = {'Z': 2466061410.035, 'F0': 2466062342.228, 'F1': 2466061099.303, 'pPs': 1233785186.573, 'oPs': 1233607228.081}   # 912 engine lines (MHz)
MEAS = {'Z': 2466061413.187, 'F0': 2466062345.324, 'F1': 2466061102.475, 'oPs': 1233607216.4}   # Parthey 2011 (centroid, F=0, F=1), Fee 1993
def m915(p):
    h, c, st = load(open(p)); n_ = len(c['t']); r = dict(st=st, ncyc=n_)
    if n_ < 10: return r
    M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; k0 = int(0.8 * n_); a, b = int(0.7 * n_), int(0.9 * n_); dr = lambda x: x[b:].mean() - x[a:k0].mean()
    J = c['J_tot'][k0:].mean(); L = c['L'][k0:].mean(); E = c['EJ'][k0:].mean(); Ev = c['Eev'][k0:].mean(); Ev1 = c['Eev1'][k0:].mean(); R = Rref(mu, M, h['C'], J, L)
    Dk = E + mu / (2 * J * J); Dv = Ev + mu / (2 * J * J); Dser = c['Eev'] + mu / (2 * c['J_tot'] ** 2)
    r.update(J=J, L=L, E=E, Ev=Ev, Ev1=Ev1, D=Dk, Dv=Dv, R=R, d=(Dk - R) * M2E, dv=(Dv - R) * M2E, rv=Dv / R - 1, q1=np.abs(c['Eev'] - c['Eev1']).max() * M2E,
             dJ=dr(c['J_tot']), dL=dr(c['L']), dD=dr(Dser) * M2E, tend=c['t'][-1])
    return r
F = {}
for p in sorted(glob.glob(os.path.join(O, '*.txt'))):
    nm = os.path.basename(p)[:-4]; _, v, sp, ch, ns, ls = nm.split('_'); F[(v, sp, ch, int(ns[1:]), int(ls[1:]))] = dict(name=nm, **m915(p))
pr(f"=== biegi ({len(F)}) ===")
for k in sorted(F):
    r = F[k]
    if 'D' not in r: pr(f"  {r['name']:18s} za malo cykli ({r['ncyc']}) {r['st'] or ''}"); continue
    pr(f"  {r['name']:18s} J {r['J']:.9f} L {r['L']:.9f} E_k {r['E']:.12f} Eev {r['Ev']:.12f} D {r['D']:+.6e} D_ev {r['Dv']:+.6e} R_ref {r['R']:+.6e}"
       f" delta {r['d']:+.3f} delta_ev {r['dv']:+.3f} ueV (r_ev {r['rv']:+.2e}) | max|Eev-Eev1| {r['q1']:.3f} ueV | dryf J {r['dJ']:+.1e} L {r['dL']:+.1e} D_ev {r['dD']:+.3f} ueV"
       f" t_k {r['tend']:.0f} {r['st'] or ''}")
good = lambda *ks: all(k in F and 'D' in F[k] and not F[k]['st'] for k in ks)
pr("=== H915b: EEV 1 bez dwoch ostatnich pol = 914 bajtowo (b / H / L) ===")
tf = tarfile.open(os.path.join(D, '..', 'section-914', 'runs', 'runs914.tar.xz')); nb = tot = 0
for k in sorted(F):
    v, sp, ch, n, l2 = k; nm = F[k]['name']
    a = tf.extractfile(f"runs/{nm}.txt").read().decode().splitlines(); b = open(os.path.join(O, nm + '.txt')).read().splitlines()
    g = len(a) == len(b)
    if g:
        for x, y in zip(a, b):
            if x.startswith('# k t'): g &= y == x + ' Eev Eev1'
            elif x.startswith('#') or not x.strip(): g &= x == y
            else: g &= y.rsplit(' ', 2)[0] == x
    nb += g; tot += 1
    if not g: pr(f"  {nm}: ROZNE")
pr(f"H915b: {'TAK' if nb == tot == 45 else 'NIE'} ({nb} / {tot})")
pr("=== H915f: Eev, Eev1 F=0, F=1 = Z (o-Ps = p-Ps) ===")
def evc(v, sp, ch, n, l2): return [x.split()[-2:] for x in open(os.path.join(O, f"V_{v}_{sp}_{ch}_n{n}_L{l2}.txt")).read().splitlines() if not x.startswith('#') and x.strip()]
okf = {'F0': True, 'F1': True, 'oPs': True}
for v in VARS:
    for n, l2 in ST:
        z = evc(v, 'H', 'Z', n, l2); pp = evc(v, 'P', 'pPs', n, l2)
        for ch, ref, sp in (('F0', z, 'H'), ('F1', z, 'H'), ('oPs', pp, 'P')):
            g = evc(v, sp, ch, n, l2) == ref; okf[ch] &= g
            if not g: pr(f"  {v} {ch} ({n}, {l2}/2): ROZNE")
pr(f"H915f: F0 {'T' if okf['F0'] else 'N'}, F1 {'T' if okf['F1'] else 'N'} -> {'TAK' if okf['F0'] and okf['F1'] else 'NIE'}   (Ps: o-Ps = p-Ps {'T' if okf['oPs'] else 'N'})")
def rule(name, test, txt, chs=('Z', 'F0', 'F1'), sp='H'):
    pr(f"=== {name} ===  {txt}"); res = {}
    for ch in chs:
        ok = True; parts = []
        for n, l2 in ST:
            g, s = test(sp, ch, n, l2); ok &= g; parts.append(f"({n}, {l2}/2) {s} {'T' if g else 'N'}")
        res[ch] = ok; pr(f"  {sp} {ch:3s}: " + '; '.join(parts))
    return res
def te(sp, ch, n, l2):
    if not good(('b', sp, ch, n, l2), ('H', sp, ch, n, l2)): return False, 'brak / STOP'
    b, h = F[('b', sp, ch, n, l2)], F[('H', sp, ch, n, l2)]; x = h['dv'] - b['dv']
    return abs(x) <= 0.1, f"delta_ev H {b['dv']:+.3f} H/2 {h['dv']:+.3f} roznica {x:+.3f} ueV (stare delta {b['d']:+.3f} / {h['d']:+.3f})"
re_ = rule('H915e (GLOWNA E)', te, '|delta_ev(H/2) - delta_ev(H)| <= 0,1 ueV')
pr(f"H915e: " + ', '.join(f"{c} {'T' if re_[c] else 'N'}" for c in re_) + f" -> {'TAK' if all(re_.values()) else 'NIE'}")
def tz(sp, ch, n, l2):
    if not good(('b', sp, ch, n, l2)): return False, 'brak / STOP'
    x = F[('b', sp, ch, n, l2)]['dv'] - D914Z[(n, l2)]; return abs(x) <= 0.2, f"delta_ev {F[('b', sp, ch, n, l2)]['dv']:+.3f} wobec 914 H->0 {D914Z[(n, l2)]:+.3f}: {x:+.3f} ueV"
rz = rule('H915z', tz, '|delta_ev(b) - delta(914, H -> 0)| <= 0,2 ueV')
pr(f"H915z: " + ', '.join(f"{c} {'T' if rz[c] else 'N'}" for c in rz) + f" -> {'TAK' if all(rz.values()) else 'NIE'}")
def tl(sp, ch, n, l2):
    if not good(('L', sp, ch, n, l2)): return False, 'brak / STOP'
    r = F[('L', sp, ch, n, l2)]; x = r['dv'] - r['d']; return abs(x) <= 0.02, f"LL 0 delta {r['d']:+.4f} delta_ev {r['dv']:+.4f}: {x:+.4f} ueV"
rl = rule('H915l', tl, 'LL 0: |delta_ev - delta| <= 0,02 ueV')
pr(f"H915l: " + ', '.join(f"{c} {'T' if rl[c] else 'N'}" for c in rl) + f" -> {'TAK' if all(rl.values()) else 'NIE'}")
pr("=== H915m: linia 1S-2S z orbit swobodnych (b, delta_ev): nu = nu_silnika(912) + (delta_ev(2, 1/2) - delta_ev(1, 1/2)) ===")
rm = {}; NU = {}
for sp in CHS:
    for ch in CHS[sp]:
        for v in VARS:
            if not good((v, sp, ch, 1, 1), (v, sp, ch, 2, 1)): pr(f"  {v} {sp} {ch}: brak / STOP"); continue
            sh = F[(v, sp, ch, 2, 1)]['dv'] - F[(v, sp, ch, 1, 1)]['dv']; so = F[(v, sp, ch, 2, 1)]['d'] - F[(v, sp, ch, 1, 1)]['d']; nu = ENG[ch] + sh * U2M
            s = f"  {v} {sp} {ch:3s}: nu {nu:,.3f} MHz = {2.99792458e11 / nu:.6f} nm = {nu / HA_MHZ * HA_EV:.8f} eV; prototyp - silnik {sh * U2M:+,.3f} MHz = {sh:+.3f} ueV (stary odczyt {so * U2M:+,.3f} MHz)"
            if ch in MEAS:
                dv = nu - MEAS[ch]; s += f"; wobec pomiaru {dv:+,.3f} MHz = {dv / MEAS[ch]:+.2e} = {dv / U2M:+.3f} ueV"
                if sp == 'H' and v == 'b': g = abs(dv / MEAS[ch]) <= 1e-8; rm[ch] = g; s += f" {'T' if g else 'N'}"
            if v == 'b': NU[ch] = nu
            pr(s)
pr(f"H915m: " + ', '.join(f"{c} {'T' if rm.get(c) else 'N'}" for c in ('Z', 'F0', 'F1')) + f" -> {'TAK' if all(rm.get(c) for c in ('Z', 'F0', 'F1')) else 'NIE'}")
if 'F0' in NU and 'F1' in NU: pr(f"  wodor F=1 - F=0 (b): {NU['F1'] - NU['F0']:+,.3f} MHz = {(NU['F1'] - NU['F0']) / U2M:+.4f} ueV (pomiar -1 242,85; silnik -1 242,925)")
if 'pPs' in NU and 'oPs' in NU: pr(f"  Ps o-Ps - p-Ps (b): {NU['oPs'] - NU['pPs']:+,.3f} MHz (silnik -177 958,492)")
pr("=== RAPORT: delta / delta_ev per wariant, H/2 - b, Ps ===")
for sp in CHS:
    for ch in CHS[sp]:
        for n, l2 in ST:
            if not good(*[(v, sp, ch, n, l2) for v in VARS]): pr(f"  {sp} {ch} ({n}, {l2}/2): brak / STOP"); continue
            b, h, l = (F[(v, sp, ch, n, l2)] for v in VARS)
            pr(f"  {sp} {ch:3s} ({n}, {l2}/2): delta b / H/2 / LL0 {b['d']:+.3f} / {h['d']:+.3f} / {l['d']:+.3f}; delta_ev {b['dv']:+.3f} / {h['dv']:+.3f} / {l['dv']:+.3f} ueV;"
               f" ekstrap. H->0 delta_ev {2 * h['dv'] - b['dv']:+.3f} | H/2 - b: J {h['J'] - b['J']:+.2e} L {h['L'] - b['L']:+.2e} D_ev {h['dv'] - b['dv']:+.3f} ueV"
               f" | max|Eev-Eev1| {max(b['q1'], h['q1'], l['q1']):.3f} ueV | dryf D_ev b {b['dD']:+.3f} ueV")
