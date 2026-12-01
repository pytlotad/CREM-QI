# Audit 899 POST HOC (after results, not rules): L(t) on ellipses under LL + SRET (zero-power, perpendicular force) vs 895 ref (LL 0):
# does L settle or keep drifting?  Loader and reference set = first 39 lines of ana899.py (exec'd, unchanged).
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); exec(''.join(open(os.path.join(D, 'ana899.py')).readlines()[:39]))
pr("=== POST HOC: L(t) / L0 na elipsach (S: LL 1 SRET 1; ref 895: LL 0), deciles t; dL/dt ostatnie 20 % [1/j.a.]; Delta J_phi ===")
for tag in ('W1', 'W2', 'P1', 'P2'):
    for k in KS:
        for ch in ('Z',):
            nm = f"S_{tag}_{ch}_{k}"; out = []
            for lab, P in (('S  ', R[nm]), ('ref', REFP[nm[2:]])):
                h, c, stop = load(P); n = len(c['t']); L0 = h['N0'] * math.sqrt(1 - h['E0'] ** 2); t = c['t']; L = c['L']
                dec = [L[min(n - 1, int(f * n))].mean() / L0 for f in (0.1, 0.25, 0.5, 0.75, 0.999)]
                k0 = int(0.8 * n); sl = np.polyfit(t[k0:], L[k0:], 1)[0]
                out.append(f"{lab} L/L0 " + ' '.join(f"{x:.5f}" for x in dec) + f"  dL/dt {sl:+.2e}")
            pr(f"  {nm:14s} " + ' | '.join(out))
pr("Uwaga: dL/dt x TEND (6e4) daje zmiane L w calym biegu; porownac ze spadkiem 0,1 -> 0,999.")
