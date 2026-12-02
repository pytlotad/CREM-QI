# Audit 909 POST HOC (po wynikach, nie reguly): ksztalt dphi0(q) i R0(q) -- odchylka / q, granice: prosta w q (3 punkty), prosta q 30-100, parabola w q.
import runpy, io, contextlib, numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path('ana909.py')
res, QS = g['res'], np.array(g['QS'], float); HA_EV = 27.211386245988
for (sp, ch), r in res.items():
    if r is None: continue
    F, dS, Rr = r['F'], r['dS'], r['Rr']; P = np.array([F[q]['P0'] for q in g['QS']]); R0 = np.array([F[q]['R0'] for q in g['QS']])
    print(f"{sp} {ch:3s}: (dphi0 - dphi_S) / q {' / '.join('%+.3e' % ((P[i] - dS) / QS[i]) for i in range(3))};"
          f" dphi00/dphi_S: prosta q {np.polyfit(QS, P, 1)[1] / dS:+.4f}, q 30-100 {np.polyfit(QS[:2], P[:2], 1)[1] / dS:+.4f}, parabola {np.polyfit(QS, P, 2)[2] / dS:+.4f}"
          f" | R00/R_ref: prosta q {np.polyfit(QS, R0, 1)[1] / Rr:.4f}, q 30-100 {np.polyfit(QS[:2], R0[:2], 1)[1] / Rr:.4f}, parabola {np.polyfit(QS, R0, 2)[2] / Rr:.4f};"
          f" R0 - R_ref q 30 {(R0[0] - Rr) * HA_EV * 1e6:+.2f} ueV (R_ref {Rr * HA_EV * 1e6:+.2f} ueV)")
