# Audit 906 POST HOC (po wynikach, nie reguly): R_ref i dphi_S z L_imp zamiast L_k; ekstrapolacja L_k do kappa -> 0.
import runpy, io, contextlib, numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path('ana906.py')
FIT, Rref, dphiS = g['FIT'], g['Rref'], g['dphiS']
for (sp, ch, n, l2), f in FIT.items():
    if f is None: continue
    r = f['rs'][0]; Li = l2 / 2; x = [q['k'] for q in f['rs']]; bL, L0 = np.polyfit(x, [q['Lk'] for q in f['rs']], 1)
    Ri = np.mean([Rref(q['mu'], q['M'], q['C'], q['Jt'], Li) for q in f['rs']]); Si = dphiS(r['C'], Li)
    print(f"{sp} {ch:3s} ({n}, {l2}/2): L0/L_imp {L0 / Li:.5f} | R0/R_ref(L_imp) {f['R0'] / Ri:.5f} | dphi0/dphi_S(L_imp) {f['P0'] / Si:.5f} | blokady {''.join('T' if l else 'N' for l in f['locks'])}")
