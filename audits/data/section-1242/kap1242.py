# Audit 1242: kappa of the spinless Ps levels from the full conservative 2PC (1/c^4) two-body electrodynamics: Delaunay energy E(N, J),
# Buonanno, PRD 62, 104022 (2000), Eq. (2.30) (Damour-Schafer Hamiltonian, Golubenkov-Smorodinskii order), energy in units mu alpha^2
# with a = 1/C.  Target T and q as ana1207 / kap1241 (mu = 1/2, M = 2 cancel in q).  kappa = q C^2.  Compared with the track (1207 / 1236)
# and with the exact Darwin torus (1241).
import os
import mpmath as mp
mp.mp.dps = 50
D0 = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def E230(N, J, nu, c):   # (E^R - M c^2) / (mu alpha^2), alpha = 1
    a2 = 1 / c ** 2
    return (-mp.mpf(1) / (2 * N ** 2) + a2 * (-1 / (2 * J * N ** 3) + (3 - nu) / (8 * N ** 4))
            + a2 ** 2 * (-mp.mpf(3) / (8 * J ** 2 * N ** 4) + (-5 + 3 * nu - nu ** 2) / (16 * N ** 6) + (3 - 2 * nu) / (4 * J * N ** 5) + (6 * nu - 1) / (8 * J ** 3 * N ** 3)))
def somm(N, J, c): f = (1 + (1 / c ** 2) / (N - J + mp.sqrt(J ** 2 - 1 / c ** 2)) ** 2) ** mp.mpf(-.5); return c ** 2 * (f - 1)
def tgt(N, J, nu, c): s = somm(N, J, c); return s + 1 / (2 * N ** 2) - nu / 2 * s ** 2 / c ** 2   # / mu:  mu C^2 (f-1) + mu/(2N^2) - mu^2/(2M) (f-1)^2 C^2
# V: nu = 0 -> (2.30) = Sommerfeld through a^4 (residual * c^6 constant = order a^6)
v = [(E230(mp.mpf(1), mp.mpf(.5), 0, mp.mpf(c)) - somm(mp.mpf(1), mp.mpf(.5), mp.mpf(c))) * mp.mpf(c) ** 6 for c in (1e3, 1e4)]
P(f'V (nu 0, 1S): (E230 - Sommerfeld) c^6 = {mp.nstr(v[0], 6)} / {mp.nstr(v[1], 6)} -> {"TAK" if abs(v[0] / v[1] - 1) < 1e-3 else "NIE"} (zgodne do a^4)')
nu = mp.mpf(1) / 4; K = {}
for name, N, J in (('1S', 1, .5), ('2S', 2, .5)):
    N, J = mp.mpf(N), mp.mpf(J)
    for Cv in (137, 274, 10 ** 4):
        c = mp.mpf(Cv); Dv = E230(N, J, nu, c) + 1 / (2 * N ** 2); T = tgt(N, J, nu, c); q = (Dv - T) / T; K[name, Cv] = q * c ** 2
        P(f'  {name} C {Cv}: q {mp.nstr(q, 6)}, kappa_2PC {mp.nstr(K[name, Cv], 6)}')
TOR = {'1S': 1.167, '2S': 1.156}; DAR = {'1S': -0.744132, '2S': -0.685797}
for name in ('1S', '2S'):
    k = float(K[name, 137]); d = k / TOR[name] - 1
    P(f'  {name}: kappa_2PC {k:+.4f}, Darwin (1241) {DAR[name]:+.4f}, tor {TOR[name]:+.3f}; kappa_2PC / kappa_tor - 1 = {d:+.3f} -> {"2PC" if abs(d) <= .10 else ("poza 2PC" if abs(d) > .25 else "posrednie")}')
    P(f'     czlony pola 1/c^4 ponad Darwina: kappa_2PC - kappa_D = {k - DAR[name]:+.4f}; tor - 2PC = {TOR[name] - k:+.4f}')
P('kanaly: bez spinu -- p-Ps = o-Ps z konstrukcji')
open(os.path.join(D0, 'out', 'kap1242.txt'), 'w').write('\n'.join(OUT) + '\n')
