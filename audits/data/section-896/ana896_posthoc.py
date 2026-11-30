# Audit 896 POST HOC (after results; not a rule): Delta/P corrected for the change of eccentricity of the LL 1 orbit.
# Kepler <r^-4> at fixed n: f(e) = (1 + e^2/2) (1 - e^2)^(-5/2); e from L_k: e = sqrt(1 - (L/n)^2).  Reads out/ana896.txt.
import os, re, math
D = os.path.dirname(os.path.abspath(__file__)); T = open(os.path.join(D, 'out', 'ana896.txt')).read()
f = lambda e: (1 + e * e / 2) * (1 - e * e) ** -2.5
run = {m[0]: dict(L=float(m[1])) for m in re.findall(r'^\s+(B_\S+)\s+kappa.*?L_k/L0 (\S+)', T, re.M)}
NE = {'e6': (1, 0.6), 'e2': (2, 0.8660254)}
for m in re.finditer(r'^\s+(e6|e2)\s+(Z|F0|F1)\s+(k\d+)\s*: Delta (\S+) P (\S+) Delta/P (\S+)', T, re.M):
    o, ch, k, d, p, q = m.groups(); n, e0 = NE[o]; L0 = n * math.sqrt(1 - e0 * e0); L = run[f'B_{o}_{ch}_{k}_L1']['L'] * L0
    e = math.sqrt(max(0.0, 1 - (L / n) ** 2)); c = f(e) / f(e0)
    print(f"  {o} {ch:3s} {k:4s}: L_k/L0 (LL1) {L / L0:.5f} e {e:.4f}  f(e)/f(e0) {c:.4f}  Delta/P {float(q):.4f}  Delta/(P f/f0) {float(q) / c:.4f}")
