# Audit 918, POST HOC (after the results): does the lock remember the start?  L(t) through the capture for the control K (PSTART 0) and P (PSTART 1)
# at equal parameters (1S, q 10, k 1, H 0,005); D and L_k of K vs P; holding criteria of the P 1S series; J - n vs the Sommerfeld precession term.
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
HA_EV = 27.211386245988; M2E = HA_EV * 1e6; CH = {'H': ('Z', 'F0', 'F1'), 'P': ('pPs', 'oPs')}; ARM = {'Z': 'Q', 'F0': 'F', 'F1': 'F', 'pPs': 'P', 'oPs': 'P'}
def rd(p):
    cols = None; R = []; h = {}
    for l in open(p):
        if l.startswith('# 871'): t = l.split()[2:]; h = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif l.startswith('# k t'): cols = l.split()[1:]
        elif l.strip() and not l.startswith('#'): R.append([float(x) for x in l.split()])
    q = np.array(R); return h, {c: q[:, i] for i, c in enumerate(cols)}
def at(c, T): i = int(np.searchsorted(c['t'], T)); return c['L'][min(i, len(c['t']) - 1)] - 0.5
TS = (0, 300, 1000, 3000, 10000, 30000, 59000)
pr("=== L - 1/2 w czasie (1S, q 10, k 1): K = PSTART 0 (916), P = PSTART 1; max |L - 1/2| w wychwycie; srednie okien jak trzymanie ===")
for sp in ('H', 'P'):
    for ch in CH[sp]:
        nm = f"{ARM[ch]}_{sp}_{ch}_n1_L1_q10_k10"; res = {}
        for lab in ('K', 'P'):
            h, c = rd(os.path.join(O, f"{lab}_{nm}.txt")); n = len(c['t']); k0, a, b = int(.8 * n), int(.7 * n), int(.9 * n)
            M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; E = c['Eev'][k0:].mean(); J = c['J_tot'][k0:].mean(); Dv = E + mu / (2 * J * J)
            res[lab] = dict(D=Dv, Lk=c['L'][k0:].mean() - .5, J=J - 1, dL=c['L'][b:].mean() - c['L'][a:k0].mean())
            pr(f"  {sp} {ch:3s} {lab}: " + ' '.join(f"t{T}:{at(c, T):+.2e}" for T in TS) + f" | max {np.abs(c['L'] - .5).max():.2e} | L_k - 1/2 {res[lab]['Lk']:+.3e}"
               f" dryf L {res[lab]['dL']:+.1e} J - n {res[lab]['J']:+.2e}")
        pr(f"  {sp} {ch:3s} P - K: D_ev {(res['P']['D'] - res['K']['D']) * M2E:+.3f} ueV, L_k {res['P']['Lk'] - res['K']['Lk']:+.2e}, J {res['P']['J'] - res['K']['J']:+.2e}")
pr("=== trzymanie serii P 1S (wodor): kryteria 911 per bieg (L_k / L_imp - 1 <= 1e-2, |dryf L| <= 1e-4, |dryf J_p| < 1e-6) ===")
for ch in CH['H']:
    for q in (10, 30, 100):
        for kt in ('k05', 'k10', 'k20'):
            h, c = rd(os.path.join(O, f"P_{ARM[ch]}_H_{ch}_n1_L1_q{q}_{kt}.txt")); n = len(c['t']); k0, a, b = int(.8 * n), int(.7 * n), int(.9 * n)
            Jp = c['J_tot'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / (2 * math.pi); dL = c['L'][b:].mean() - c['L'][a:k0].mean(); dr = Jp[b:].mean() - Jp[a:k0].mean()
            bad = (['dryf L'] if abs(dL) > 1e-4 else []) + (['dryf J'] if abs(dr) >= 1e-6 else [])
            if bad: pr(f"  P {ch} q{q} {kt}: dryf L {dL:+.2e}, dryf J {dr:+.2e} -> N ({', '.join(bad)})")
pr("=== J - n wobec czlonu precesji L (dtheta - 2 pi) / 2 pi = L * 2 pi (L / sqrt(L^2 - a^2) - 1) / 2 pi (1S, L = 1/2, C 137) ===")
al = 1 / 137.0; pr(f"  L dphi_S / 2 pi = {0.5 * (0.5 / math.sqrt(0.25 - al * al) - 1):+.3e} (por. J - n pod blokada Z ~ +6e-5, F ~ +1,2e-4)")
