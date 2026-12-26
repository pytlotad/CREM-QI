# prediction for 1344 (theory): 1342 map, O(N) recursion (radial overlap neglected, >= 0.98), initial field = Nold coherent passes of J = 1
import math, numpy as np
def runmap(mu, U0, Nold, D0, J0=0.95, tmax_u=0.06):
    W = 0.5 / mu; J, t, k = J0, 0.0, 0; S = Nold * math.exp(-(W * mu) ** 2 / 2) * complex(math.cos(D0), math.sin(D0)); Jmin = Jmax = J
    while t * U0 < tmax_u:
        T = 2 * math.pi * J ** 3 / mu; D = math.atan2(S.imag, S.real) if abs(S) > 0 else 0.0
        if k == 0 and Nold == 0: D = 0.0   # empty field: no guidance in the first pass
        w = math.exp(-(J * W / (J * J / mu)) ** 2 / 2); Jn = J + U0 * T * J * math.sin(D)
        # old field pattern winds 2 pi per revolution: relative to the source (2 pi J per pass) it rotates by -2 pi (J - 1); own traces rotate by -2 pi J
        S = S * complex(math.cos(-2 * math.pi * Jn), math.sin(-2 * math.pi * Jn)) + w * complex(math.cos(-2 * math.pi * Jn), math.sin(-2 * math.pi * Jn))
        t += T; J = Jn; k += 1; Jmin = min(Jmin, J); Jmax = max(Jmax, J)
        if abs(J - 1) < .005: return t * U0, J, Jmin, Jmax
    return float('nan'), J, Jmin, Jmax
for name, mu, U0, Nold, tu in (('H', 1 / (1 + 1 / 1836.15267343), 2e-7, 7960, 0.06), ('Ps', 0.5, 4e-6, 3980, 0.2)):
    for N in (0, 30, 300, Nold):
        res = [runmap(mu, U0, N, d0, tmax_u=tu) for d0 in np.arange(0, 2 * math.pi, math.pi / 4)]
        print(name, 'Nold', N, ' '.join(f'(tU {x[0]:.4f} J {x[1]:.4f} [{x[2]:.4f},{x[3]:.4f}])' for x in res), flush=True)
