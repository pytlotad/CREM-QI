# Audit 907 POST HOC (po wynikach, nie reguly): ekstrapolacja L_k do kappa -> 0 (L0), R_ref i dphi_S z L_imp oraz z L0; J_tot - n.
import runpy, io, contextlib, numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path('ana907.py')
R, Rref, dphiS, series, KS = g['R'], g['Rref'], g['dphiS'], g['series'], g['KS']
keys = sorted({k[:6] for k in R})
for key in keys:
    f = series(*key)
    if f is None: continue
    rs = f['rs']; x = [r['k'] for r in rs]; Li = rs[0]['Li']; bL, L0 = np.polyfit(x, [r['Lk'] for r in rs], 1); bJ, J0 = np.polyfit(x, [r['Jt'] for r in rs], 1)
    Ri = np.mean([Rref(r['mu'], r['M'], r['C'], r['Jt'], Li) for r in rs]); R0L = np.mean([Rref(r['mu'], r['M'], r['C'], r['Jt'], L0) for r in rs])
    print(f"{'_'.join(map(str, key)):22s} L0/L_imp {L0 / Li:.5f} J0-n {J0 - rs[0]['n']:+.2e} | R0/R_ref: L_k {f['R0'] / f['Rr']:.5f} L_imp {f['R0'] / Ri:.5f} L0 {f['R0'] / R0L:.5f}"
          f" | dphi0/dphi_S: L_k {f['P0'] / f['dS']:.5f} L_imp {f['P0'] / dphiS(rs[0]['C'], Li):.5f} L0 {f['P0'] / dphiS(rs[0]['C'], L0):.5f}")
