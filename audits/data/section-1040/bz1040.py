# Audit 1040: Barut-Zanghi (source convention zdot = +i pi-slash z, audit 1039) in the Coulomb field of a fixed nucleus,
# against a reference H = sqrt(1+p^2) - k/r + lambda k s L_z / r^3.  hbar = c = m = e = 1.  Usage: bz1040.py bz|ref k L s
import numpy as np, sys
from scipy.integrate import solve_ivp
mode, k, L, s = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
ecc = 0.3; lam = 0.5
a = L*L/(k*(1-ecc*ecc)); rp = a*(1-ecc); p = L/rp
Torb = 2*np.pi*a**1.5/np.sqrt(k); tend = 3.35*Torb
I2 = np.eye(2); Z2 = np.zeros((2, 2))
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.array([[1, 0], [0, -1]], complex)
g = [np.block([[I2, Z2], [Z2, -I2]]).astype(complex)] + [np.block([[Z2, q], [-q, Z2]]) for q in (sx, sy, sz)]
g0 = g[0]; A = [g0@gm for gm in g]
S12 = 0.25j*(g[1]@g[2]-g[2]@g[1]); A12 = g0@S12
def vel(z): return np.array([np.real(np.conj(z)@Am@z) for Am in A])
def rhs_bz(tau, y):
    z = y[0:4] + 1j*y[4:8]; x = y[9:12]; pi = y[12:16]
    sl = g0*pi[0] - g[1]*pi[1] - g[2]*pi[2] - g[3]*pi[3]
    zd = 1j*(sl@z)
    v = vel(z)
    r = np.sqrt(x@x); eE = -k*x/r**3
    pid = np.concatenate([[eE@v[1:]], eE*v[0]])
    return np.concatenate([zd.real, zd.imag, v, pid])
def rhs_ref(t, y):
    x, yy, px, py = y; r2 = x*x+yy*yy; r = np.sqrt(r2); r3 = r*r2; r5 = r3*r2
    E = np.sqrt(1+px*px+py*py); Lz = x*py - yy*px; c = lam*k*s
    return np.array([px/E - c*yy/r3, py/E + c*x/r3,
                     -(k*x/r3 + c*(py/r3 - 3*Lz*x/r5)), -(k*yy/r3 + c*(-px/r3 - 3*Lz*yy/r5))])
if mode == 'bz':
    E0 = np.sqrt(1+p*p); chi = np.array([1, 0], complex) if s > 0 else np.array([0, 1], complex)
    sp = sy*p
    u = np.sqrt((E0+1)/2)*np.concatenate([chi, sp@chi/(E0+1)])
    y0 = np.concatenate([u.real, u.imag, [0, rp, 0, 0], [E0, 0, p, 0]])
    def ev(tau, y): return y[9:12]@vel(y[0:4]+1j*y[4:8])[1:]
    ev.direction = 1
    sol = solve_ivp(rhs_bz, (0, tend), y0, method='DOP853', rtol=1e-12, atol=1e-13, events=ev, dense_output=False,
                    t_eval=np.linspace(0, tend, 201))
    Y = sol.y_events[0]; pos = Y[:, 9:11]
    def inv(y):
        z = y[0:4]+1j*y[4:8]; x = y[9:12]; pi = y[12:16]
        return pi[0]-k/np.sqrt(x@x), x[0]*pi[2]-x[1]*pi[1] + np.real(np.conj(z)@A12@z)
    I = np.array([inv(sol.y[:, j]) for j in range(sol.y.shape[1])])
    drift = f"max|dE/E0| {np.max(np.abs(I[:,0]-I[0,0]))/abs(I[0,0]):.2e}  max|dJz/Jz| {np.max(np.abs(I[:,1]-I[0,1]))/abs(I[0,1]):.2e}"
else:
    y0 = np.array([rp, 0, 0, p])
    def ev(t, y): return y[0]*rhs_ref(t, y)[0] + y[1]*rhs_ref(t, y)[1]
    ev.direction = 1
    sol = solve_ivp(rhs_ref, (0, tend), y0, method='DOP853', rtol=1e-13, atol=1e-13, events=ev, t_eval=np.linspace(0, tend, 201))
    pos = sol.y_events[0][:, 0:2]
    def Hf(y):
        x, yy, px, py = y; r = np.hypot(x, yy); return np.sqrt(1+px*px+py*py) - k/r + lam*k*s*(x*py-yy*px)/r**3
    H = np.array([Hf(sol.y[:, j]) for j in range(sol.y.shape[1])])
    drift = f"max|dH/H| {np.max(np.abs(H-H[0]))/abs(H[0]):.2e}"
tev = sol.t_events[0]; r = np.hypot(pos[:, 0], pos[:, 1])
# keep one event per periapsis passage: events with r < rp*(1+0.01), clustered within Torb/4, minimum r in cluster
keep = []
for i in np.argsort(tev):
    if r[i] > rp*1.01: continue
    if keep and tev[i] - tev[keep[-1]] < Torb/4:
        if r[i] < r[keep[-1]]: keep[-1] = i
        continue
    keep.append(i)
ang = np.unwrap(np.arctan2(pos[keep, 1], pos[keep, 0]))
nturn = np.round((tev[keep]-tev[keep[0]])/Torb) if mode == 'ref' else None
prec = np.diff(ang)   # wrapped angles: unwrap gives the small advance directly
line = (f"{mode} k {k} L {L} s {s:+.1f} a {a:.4f} rp {rp:.4f} v_p {p/np.sqrt(1+p*p):.5f}  peryapsis n {len(keep)} (zdarzen {len(tev)})"
        f"  precesja/obieg {np.mean(prec):.12e} rozrzut {np.std(prec):.2e}  {drift}")
print(line)
open(f"out/runs/{mode}_k{k:g}_L{L:g}_s{'+' if s>0 else '-'}.txt", 'w').write(line + "\n" + " ".join(f"{q:.15e}" for q in prec) + "\n")
