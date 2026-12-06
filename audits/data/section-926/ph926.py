# Audit 926 POST HOC (after H926k NIE at Q2, not a rule): narrow-kernel limit of R_pred on 1S with short memory and small precession, so that
# W << pericentre curvature radius (0,134) and the precession offset over the memory << W.  Uses run() from coh926.py (criterion of POPRAWKA 1).
from coh926 import run, MUH
for W, G, p, Nt in ((0.1, 1e-3, 1.04e-4, 2048), (0.1, 3e-2, 1e-5, 4096), (0.05, 3e-2, 1e-5, 8192), (0.02, 3e-2, 1e-5, 8192), (0.01, 3e-2, 1e-6, 16384)):
    r = run(1, 0.5, MUH, W, G, p, Nt)
    print(f"PH 1S W {W} GAM {G:.0e} p {p:.0e} Nt {Nt} cykle {r['KM']}: R_pred {r['R']:+.4f} R_max {r['Rmax']:+.4f} thps_pred {r['thps']:+.4f} rms fazy {r['rms']:.1e}", flush=True)
