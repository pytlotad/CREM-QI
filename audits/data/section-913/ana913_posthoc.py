# Audit 913 POST HOC (after results, not rules): (a) H913r for F channels with J_tot (energy column follows J_tot, not J_phi);
# (b) drift of D = E + mu / 2 J^2 (E and J drift together); (c) free-orbit D / R_ref at q 10 / 30 / 100; (d) jump split S = omega (J0 - n) + omega (n - J_swob).
import io, contextlib, os
__file__ = os.path.abspath('ana913.py')
with contextlib.redirect_stdout(io.StringIO()): exec(open('ana913.py').read().split('res = {}')[0])
def Dser(lines, n, l2):
    h, c, st = load(lines); n_ = len(c['t']); M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; Dv = c['EJ'] + mu / (2 * c['J_tot'] ** 2)
    return Dv[int(0.9 * n_):].mean() - Dv[int(0.7 * n_):int(0.8 * n_)].mean()
for sp in ('H', 'P'):
    pr(f"=== {'wodor' if sp == 'H' else 'Ps'} ===")
    for ch in CH[sp]:
        for n, l2, au in ST:
            f0 = F[(sp, ch, n, l2, 0)]; lab = f"{ch:3s} ({n}, {l2}/2)"; out = []
            for q in QF:
                f = F[(sp, ch, n, l2, q)]; Rt = Rref(f['mu'], f['M'], f['C'], f['Jt'], f['L']); Dt = f['E'] + f['mu'] / (2 * f['Jt'] ** 2)
                out.append(f"q {q}: D/R_ref {Dt / Rt:.5f} ({(Dt - Rt) * M2E:+.3f} ueV)")
            dd = Dser(open(os.path.join(O, f0['name'] + '.txt')), n, l2)
            pr(f"  {lab} z J_tot: " + '; '.join(out) + f" | q 0 dryf D {dd:+.1e} Ha ({dd * M2E:+.3f} ueV), J_tot - n {f0['Jt'] - n:+.3e}")
            for q in QS:
                f = F[(sp, ch, n, l2, q)]; g = LK[(sp, ch, n, l2, q)]; S = g['E0'] - f['E']
                pr(f"     q {q:3d}: S {S:+.4e} = omega (J0 - n) {f['om'] * (g['J0'] - n):+.4e} + omega (n - J_swob) {f['om'] * (n - f['Jp']):+.4e} + reszta {S - f['om'] * (g['J0'] - f['Jp']):+.2e};"
                   f" J0 - n {g['J0'] - n:+.3e}, J_swob - n {f['Jp'] - n:+.3e}, przesuniecie chi {f['Jp'] - f0['Jp']:+.3e}")
