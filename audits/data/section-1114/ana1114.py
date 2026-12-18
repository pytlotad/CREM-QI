# Audit 1114: rules H1114h, q, p, s, t (prereg1114.txt).  RUNS=<out/runs> A11=<unpacked runs of 1111> python3 -B ana1114.py [SC = time scale for dry runs]
# Reading of 1112 (J_orb = J_tot + Lcm p), D as in 1097 / 1111.  Line = <D(2P3/2)> - <D(2P1/2)> in the SAME window, sin^4 weights; deviation from Dirac + a_e + proton.
# 2P3/2: P (1114, start J 2, L 2, to 1e6), Q (1114, start J 2.0006454, L 2);  2P1/2: N (1111, tuned start), K (1111, nominal start), both to 1e6, H 0.0025.
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ['RUNS']; A11 = os.environ['A11']; SC = float(os.environ.get('SC', 1))
p = os.path.join(D, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
RUNS = os.environ['RUNS']; H = {}; pr = lambda t: print(t, flush=True)
def rdw(d, nm, L0): r = rd(os.path.join(d, nm + '.txt'), L0, 1); r['t'] = r['t'] / (SC if d == RUNS else 1); return r
W7 = [(3e5 + 1e5 * i, 4e5 + 1e5 * i) for i in range(7)]; LW, HV = (3e5, 1e6), ((3e5, 6.5e5), (6.5e5, 1e6)); ok = True; S = {}; MHZ = 4.135667696e-3
for c in ('F0', 'F1'):
    R = {k: rdw(RUNS, k + '_' + c, 2.) for k in 'PQ'}; R.update({k: rdw(A11, k + '_' + c, 1.) for k in 'NK'}); R['P11'] = rdw(A11, 'P_' + c, 2.); ok &= all(R[k]['ok'] for k in 'PQNK')
    n = min(len(R['P']['D']), len(R['P11']['D'])) - 1; S['eq', c] = float(np.max(np.abs(R['P']['D'][:n] - R['P11']['D'][:n])))
    ln = lambda u, m, w: av(R[u], 'D', *w) - av(R[m], 'D', *w) - DIR[2] - R[u]['pr'] + R[m]['pr']
    for u in 'PQ':
        for m in 'NK': S[u + m, c] = ln(u, m, LW)
    S['win', c] = [ln('P', 'N', w) for w in W7]; S['hv', c] = [ln('P', 'N', w) for w in HV]
    pr(f"{c}: P(1114) = P(1111) do t {R['P']['t'][n - 1]:.0f}: max |dD| {S['eq', c]:.1e} MHz")
    S['pw', c] = [av(R['P'], 'D', *w) for w in W7]; S['ph', c] = [av(R['P'], 'D', *w) for w in HV]
    for u in 'PQ': pr(f"{c}: poziom 2P3/2 {u}: okna 100 tys. od 300 tys. " + ' '.join(f"{av(R[u], 'D', *w):+.4f}" for w in W7) + f"; 50-300 tys. {av(R[u], 'D', 5e4, 3e5):+.4f}; srednie x {av(R[u], 'x', *LW):+.2e}")
    for m in 'NK': pr(f"{c}: poziom 2P1/2 {m}: okna 100 tys. od 300 tys. " + ' '.join(f"{av(R[m], 'D', *w):+.4f}" for w in W7))
    pr(f"{c}: linia PN, okna 100 tys.: " + ' '.join(f"{v:+.4f}" for v in S['win', c]) + f"; std {np.std(S['win', c], ddof=1):.4f}; polowy {S['hv', c][0]:+.4f} / {S['hv', c][1]:+.4f}")
    pr(f"{c}: okno 300 tys. - 1e6: PN {S['PN', c]:+.4f}, PK {S['PK', c]:+.4f}, QN {S['QN', c]:+.4f}, QK {S['QK', c]:+.4f} MHz")
    m4 = np.mean([S[k, c] for k in ('PN', 'PK', 'QN', 'QK')]); e = np.std(S['win', c], ddof=1) / math.sqrt(7); S['m', c] = m4; S['e', c] = e
    t = DIR[2] + AE(2, 2., .5) - AE(2, 1., -.5) + R['P']['pr'] - R['N']['pr'] + m4; S['t', c] = t
    pr(f"{c}: WYNIK odchylka {m4:+.4f} +- {e:.4f} MHz = {m4 * MHZ:+.1e} +- {e * MHZ:.1e} ueV; linia {t:.4f} MHz = {29979.2458 / t:.5f} cm = {t * EV:.5f} ueV")
tm = (S['t', 'F0'] + S['t', 'F1']) / 2; pr(f"srednia F: {tm:.4f} MHz = {29979.2458 / tm:.5f} cm = {tm * EV:.5f} ueV; od pomiaru 10 969,045(15) MHz: {tm - 10969.045:+.4f} MHz = {(tm - 10969.045) * MHZ:+.1e} ueV")
H['h'] = ok and all(S['eq', c] <= 1e-9 for c in ('F0', 'F1'))
H['q'] = all(abs(S['QN', c] - S['PN', c]) <= .005 for c in ('F0', 'F1'))
H['p'] = all(np.std(S['pw', c], ddof=1) <= .002 and abs(S['ph', c][1] - S['ph', c][0]) <= .002 for c in ('F0', 'F1'))
H['s'] = all(np.std(S['win', c], ddof=1) <= .005 for c in ('F0', 'F1'))
H['t'] = all(abs(S['hv', c][1] - S['hv', c][0]) <= .005 for c in ('F0', 'F1'))
for c in ('F0', 'F1'): pr(f"{c}: poziom P std okien {np.std(S['pw', c], ddof=1):.4f}, polowy {S['ph', c][1] - S['ph', c][0]:+.4f} MHz")
for q in 'hqpst': pr(f"H1114{q}: {'TAK' if H[q] else 'NIE'}")
