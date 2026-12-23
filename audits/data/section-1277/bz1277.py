# Audit 1277: internal phase of the Barut-Zanghi electron on a Coulomb orbit (system and start exactly as bz1040.py: source convention
# zdot = +i pi-slash z, eE = -k x / r^3, hbar = c = m = e = 1, k 1, L 25, e 0,3, spin +z / -z).  Is the phase gained per orbit the
# action S0 = oint pi . dx (rule "phase = S / hbar"), or the proper-time clock m tau (closed in 603 / 691 / 452)?
# Extra integrated variables: theta (dtheta/dtau = Im(zbar zdot) / (zbar z)), S0 (dS0/dtau = pi_i v^i).  Per orbit between periapsis passages:
# dtau, dt, dtheta, dS0;  Rm = (dt - dtheta) / dS0 (Compton reference m t),  RE = (E dt - dtheta) / dS0 (reference E t, E = pi^0 - k/r).
import os, numpy as np
from scipy.integrate import solve_ivp
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
k, L, ecc = 1.0, 25.0, 0.3
a = L * L / (k * (1 - ecc * ecc)); rp = a * (1 - ecc); p = L / rp; Torb = 2 * np.pi * a ** 1.5 / np.sqrt(k); tend = 3.35 * Torb
I2 = np.eye(2); Z2 = np.zeros((2, 2))
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.array([[1, 0], [0, -1]], complex)
g = [np.block([[I2, Z2], [Z2, -I2]]).astype(complex)] + [np.block([[Z2, q], [-q, Z2]]) for q in (sx, sy, sz)]
g0 = g[0]; A = [g0 @ gm for gm in g]
def vel(z): return np.array([np.real(np.conj(z) @ Am @ z) for Am in A])
def slash(pi): return g0 * pi[0] - g[1] * pi[1] - g[2] * pi[2] - g[3] * pi[3]
def rhs(tau, y):
    z = y[0:4] + 1j * y[4:8]; x = y[9:12]; pi = y[12:16]
    zd = 1j * (slash(pi) @ z); v = vel(z); r = np.sqrt(x @ x); eE = -k * x / r ** 3
    pid = np.concatenate([[eE @ v[1:]], eE * v[0]])
    zb = np.conj(z) @ g0; th = np.imag(zb @ zd) / np.real(zb @ z)
    return np.concatenate([zd.real, zd.imag, v, pid, [th, pi[1:] @ v[1:]]])
res = {}
for s in (+1, -1):
    E0 = np.sqrt(1 + p * p); chi = np.array([1, 0], complex) if s > 0 else np.array([0, 1], complex)
    u = np.sqrt((E0 + 1) / 2) * np.concatenate([chi, (sy * p) @ chi / (E0 + 1)])
    y0 = np.concatenate([u.real, u.imag, [0, rp, 0, 0], [E0, 0, p, 0], [0, 0]])
    def ev(tau, y): return y[9:12] @ vel(y[0:4] + 1j * y[4:8])[1:]
    ev.direction = 1
    sol = solve_ivp(rhs, (0, tend), y0, method='DOP853', rtol=1e-12, atol=1e-13, events=ev, t_eval=np.linspace(0, tend, 401))
    def inv(y):
        z = y[0:4] + 1j * y[4:8]; zb = np.conj(z) @ g0; x = y[9:12]; pi = y[12:16]
        return np.real(zb @ z), np.real(zb @ slash(pi) @ z), pi[0] - k / np.sqrt(x @ x)
    I = np.array([inv(sol.y[:, j]) for j in range(sol.y.shape[1])]); dI = np.max(np.abs(I - I[0]), 0) / np.abs(I[0])
    Y = sol.y_events[0]; tev = sol.t_events[0]; r = np.linalg.norm(Y[:, 9:12], axis=1); keep = []
    for i in np.argsort(tev):
        if r[i] > rp * 1.01: continue
        if keep and Y[i, 8] - Y[keep[-1], 8] < Torb / 4:
            if r[i] < r[keep[-1]]: keep[-1] = i
            continue
        keep.append(i)
    E = I[0, 2]; H = I[0, 1]; rows = []
    for i, j in zip(keep[:-1], keep[1:]):
        dtau = tev[j] - tev[i]; dt = Y[j, 8] - Y[i, 8]; dth = Y[j, 16] - Y[i, 16]; dS = Y[j, 17] - Y[i, 17]
        rows.append((dtau, dt, dth, dS, dth / (H * dtau) - 1, (dt - dth) / dS, (E * dt - dth) / dS))
    res[s] = rows
    P(f"spin {'+' if s > 0 else '-'}z: v_p {p / np.sqrt(1 + p * p):.5f}, a {a:.3f}, obiegow {len(rows)}; zbar z {I[0, 0]:.12f} (dryf {dI[0]:.1e}), "
      f"H {H:.12f} (dryf {dI[1]:.1e}), E {E:.12f} (dryf {dI[2]:.1e})")
    for q, rw in enumerate(rows):
        P(f"  obieg {q + 1}: dtau {rw[0]:.6f} dt {rw[1]:.6f} dtheta {rw[2]:.6f} S0 {rw[3]:.6f} = 2pi x {rw[3] / (2 * np.pi):.6f}; "
          f"dtheta / (H dtau) - 1 {rw[4]:+.1e}; Rm {rw[5]:.6f}; RE {rw[6]:+.6f}")
allr = [rw for s in res for rw in res[s]]
K = all(True for _ in [0]) and max(abs(rw[4]) for rw in allr) <= 1e-9
P(f"H1277f (faza na obieg = H dtau, czyli zegar czasu wlasnego, do 1e-9): {'TAK' if K else 'NIE'} (max {max(abs(rw[4]) for rw in allr):.1e})")
Rm = [rw[5] for rw in allr]; RE = [rw[6] for rw in allr]
okm = all(0.49 <= x <= 0.51 for x in Rm); oke = all(abs(x) <= 0.01 for x in RE)
P(f"H1277m (Rm = (dt - dtheta) / S0 w [0,49; 0,51]): {'TAK' if okm else 'NIE'} ({min(Rm):.6f} .. {max(Rm):.6f})")
P(f"H1277e (|RE| = |(E dt - dtheta) / S0| <= 0,01): {'TAK' if oke else 'NIE'} ({min(RE):+.2e} .. {max(RE):+.2e})")
P(f"H1277 (GLOWNA: faza BZ nie liczy S0 -- ani Rm, ani RE nie jest 1 +- 0,05): {'TAK' if all(abs(x - 1) > 0.05 for x in Rm + RE) else 'NIE'}")
n = min(len(res[1]), len(res[-1]))
P('RAPORT spin +z minus -z, dtheta na obieg: ' + ' '.join(f"{res[1][q][2] - res[-1][q][2]:+.3e}" for q in range(n)) + '  (S0: ' + ' '.join(f"{res[1][q][3] - res[-1][q][3]:+.3e}" for q in range(n)) + ')')
P('kanaly: jadro nieskonczenie ciezkie bez spinu -> wodor F = 0 = F = 1 z konstrukcji; p-Ps / o-Ps nie liczone (uklad BZ dla dwoch cial niedostepny)')
open(os.path.join(D, 'out', 'bz1277.txt'), 'w').write('\n'.join(OUT) + '\n')
