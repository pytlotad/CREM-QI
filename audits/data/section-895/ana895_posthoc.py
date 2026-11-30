# Audit 895 POST HOC (after results): lock stiffness S = (J_phi(894) - J_phi(895)) kappa / (dE/dt(x0) - dE/dt(x1)), per orbit and species.
import os, re
D = os.path.dirname(os.path.abspath(__file__))
t4 = open(os.path.join(D, '..', 'section-894', 'out', 'ana894.txt')).read(); t5 = open(os.path.join(D, 'out', 'ana895.txt')).read()
def jp(t, nm): return float(re.search(rf"  {re.escape(nm)}\s+J_tot - n \S+ dJ \S+ J_phi - n ([-+0-9.e]+)", t).group(1))
def rate(sp, ch, o, x): return float(re.search(rf"  {sp} {ch}\s+{o}\s*: dE/dt x0 (\S+) .*? x1 (\S+) ", t5).group(1 if x == 0 else 2))
mu = {'H': 1836.15267343 / 1837.15267343, 'P': 0.5}
print("POST HOC 895: sztywnosc blokady S = Delta J_phi * kappa / Delta(dE/dt)  (Delta = 894 - 895; kappa k x (-0,2e-6 / mu))")
for sp, chs, rows in (('H', ('Z', 'F0', 'F1'), (('C', 'c', [('', 1)]), ('W1', 'e6', [('_k05', .5), ('_k10', 1), ('_k20', 2)]), ('W2', 'e2', [('_k05', .5), ('_k10', 1), ('_k20', 2)]))),
                      ('P', ('Z', 'pPs', 'oPs'), (('CP', 'c', [('', 1)]), ('P1', 'e6', [('_k05', .5), ('_k10', 1), ('_k20', 2)]), ('P2', 'e2', [('_k10', 1), ('_k20', 2)])))):
    for tag, o, ks in rows:
        for ch in chs:
            dr = rate(sp, ch, o, 0) - rate(sp, ch, o, 1); out = []
            for suf, k in ks:
                nm = f"{tag}_{ch}{suf}"; d = jp(t4, nm) - jp(t5, nm); kap = -0.2e-6 * k / mu[sp]; out.append(f"k{k:g}: dJ {d:+.3e} S {d * kap / dr:+.3e}")
            print(f"  {sp} {tag:2s} {ch:3s} ({o}, dE/dt x0 - x1 {dr:+.3e}): " + "; ".join(out))
