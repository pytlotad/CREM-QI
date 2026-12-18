# Audit 1142: prediction BEFORE runs.  Law (5) of 1098 with mu^2 (recoil): E_a = a s mu^2 / (n^3 C^2 L (L - s)), i.e. AE() of ana1097 times mu.
# Level at g = 1 (a = -1/2, AEPSI 2) minus level of the spinless atom (L 3/2):  pd = [E_S(L) - E_S(3/2)] + mu * AE(2, L, s) / a_e * (-1/2).
import os
D = os.path.dirname(os.path.abspath(__file__)); P = os.path.join(D, '..', 'section-1097', 'ana1097.py'); s = open(P).read().replace('os.path.abspath(__file__)', repr(os.path.abspath(P)))
exec(s[:s.index("CH, KS = ")])
SZ = lambda n, L: HA * float(ES(n - L, L))
for L, sg, nm in ((1., -.5, '2P1/2'), (2., .5, '2P3/2')):
    geo = SZ(2, L) - SZ(2, 1.5); old = geo + AE(2, L, sg) / a_e * -.5; new = geo + mu * AE(2, L, sg) / a_e * -.5
    print(f"{nm}: g = 1 minus bez spinu, prognoza z mu^2 {new:+.3f} MHz (z mu, 1098: {old:+.3f}; geometria g = 2 {geo:+.3f})")
