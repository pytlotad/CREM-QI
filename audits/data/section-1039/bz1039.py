# Audit 1039: Barut-Zanghi system (spinor form) in a uniform magnetic field.  hbar = c = m = e = 1, Dirac representation,
# metric (+,-,-,-).  zdot = -i (pi slash) z, xdot^mu = v^mu = zbar g^mu z, pidot^mu = e F^{mu nu} v_nu.
import numpy as np, sys
SGN = float(sys.argv[1]) if len(sys.argv) > 1 else -1.0   # zdot = SGN i (pi slash) z; -1 = prereg, +1 = source (5c)
from scipy.integrate import solve_ivp
I2 = np.eye(2); Z2 = np.zeros((2, 2))
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.array([[1, 0], [0, -1]], complex)
g = [np.block([[I2, Z2], [Z2, -I2]]).astype(complex)] + [np.block([[Z2, s], [-s, Z2]]) for s in (sx, sy, sz)]
eta = np.diag([1., -1., -1., -1.])
g0 = g[0]
SIG = [[0.25j*(g[a]@g[b]-g[b]@g[a]) for b in range(4)] for a in range(4)]
def bar(z): return z.conj()@g0
def vel(z): return np.array([np.real(bar(z)@g[m]@z) for m in range(4)])
def spin(z): return np.array([[np.real(bar(z)@SIG[a][b]@z) for b in range(4)] for a in range(4)])
def Fmat(Bz):  # F^{mu nu}: F^{ij} = -eps^{ijk} B_k
    F = np.zeros((4, 4)); F[1, 2] = -Bz; F[2, 1] = Bz; return F
def slash(p): return g0*p[0] - g[1]*p[1] - g[2]*p[2] - g[3]*p[3]
def rhs(tau, y, Bz):
    z = y[0:4] + 1j*y[4:8]; pi = y[12:16]
    zd = SGN*1j*(slash(pi)@z)
    v = vel(z)
    pid = Fmat(Bz)@(eta@v)
    return np.concatenate([zd.real, zd.imag, v, pid])
def uspinor(p3, up):
    E = np.sqrt(1+p3@p3); chi = np.array([1, 0], complex) if up else np.array([0, 1], complex)
    sp = sx*p3[0] + sy*p3[1] + sz*p3[2]
    return np.sqrt((E+1)/2)*np.concatenate([chi, sp@chi/(E+1)]), E
def vspinor(p3, up):   # negative-energy partner (same p), normalized vbar v = -1
    E = np.sqrt(1+p3@p3); chi = np.array([0, 1], complex) if up else np.array([1, 0], complex)
    sp = sx*p3[0] + sy*p3[1] + sz*p3[2]
    return np.sqrt((E+1)/2)*np.concatenate([sp@chi/(E+1), chi]), E
def start(p0, up, mix):
    p3 = np.array([p0, 0, 0]); u, E = uspinor(p3, up)
    z = u
    if mix > 0:
        w, _ = vspinor(p3, up); z = u + mix*w
        z = z/np.sqrt(abs(np.real(bar(z)@z)))
    pi = np.array([E, p0, 0, 0])
    return np.concatenate([z.real, z.imag, np.zeros(4), pi])
def run(x, up, mix=0.0, p0=0.01, ncyc=3):
    y0 = start(p0, up, mix)
    T = ncyc*2*np.pi/x*np.sqrt(1+p0*p0)
    ts = np.linspace(0, T, 40001)
    sol = solve_ivp(rhs, (0, T), y0, args=(x,), method='DOP853', rtol=1e-12, atol=1e-14, t_eval=ts)
    Y = sol.y
    z = Y[0:4] + 1j*Y[4:8]
    t = Y[8]; pi = Y[12:16]
    phi = np.unwrap(np.arctan2(pi[2], pi[1]))
    slope = np.polyfit(t, phi, 1)[0]
    H = np.array([eta@pi[:, k]@vel(z[:, k]) for k in range(0, Y.shape[1], 400)])
    return abs(slope), H, sol, x
out = []
def pr(*a):
    s = " ".join(str(b) for b in a); print(s); out.append(s); sys.stdout.flush()
pr("Barut-Zanghi, uniform B along z, e = m = 1, start pi = (E, 0.01, 0, 0); omega from phase of (pi_x, pi_y) vs x^0")
# controls
y0 = start(0.01, True, 0.0); z0 = y0[0:4] + 1j*y0[4:8]
S0 = spin(z0); v0 = vel(z0); pi0 = y0[12:16]
zd = SGN*1j*(slash(pi0)@z0); vdot_num = np.array([2*np.real(np.conj(bar(z0)).conj() @ np.zeros(4)) for _ in range(4)])
vdot = np.array([np.real((zd.conj()@g0)@g[m]@z0 + bar(z0)@g[m]@zd) for m in range(4)])
fourSpi = 4*S0@(eta@pi0)
pr(f"kontrola: S^12 = {S0[1,2]:.12f} (spin gora); v = {v0}; |vdot - 4 S pi| = {np.linalg.norm(vdot-fourSpi):.3e}, |vdot + 4 S pi| = {np.linalg.norm(vdot+fourSpi):.3e}"
   f" (|4 S pi| = {np.linalg.norm(fourSpi):.3e})")
solB0 = solve_ivp(rhs, (0, 200.0), y0, args=(0.0,), method='DOP853', rtol=1e-12, atol=1e-14, t_eval=np.linspace(0, 200, 2001))
vmax = max(np.linalg.norm(vel(solB0.y[0:4, k]+1j*solB0.y[4:8, k]) - v0) for k in range(2001))
pr(f"kontrola B = 0: max |v - p/m| = {vmax:.3e} (v0 = p/m: {np.linalg.norm(v0 - pi0):.3e})")
res = {}
for x in (1e-3, 1e-2):
    for mix in (0.0, 0.3):
        w = {}
        for up in (True, False):
            om, H, sol, _ = run(x, up, mix)
            w[up] = om
            pr(f"x {x:.0e} domieszka {mix} spin {'gora (moment || B)' if up else 'dol  (moment anty B)'}: omega {om:.15e}  omega/x {om/x:.12f}"
               f"  max|H - H0| {np.max(np.abs(H-H[0])):.2e}  H0 {H[0]:.12f}")
            if x == 1e-3 and mix == 0.0 and up:
                keep = sol
        C = (w[True]-w[False])/((w[True]+w[False])/2)/x
        res[(x, mix)] = C
        pr(f"   C = {C:+.6f}")
# (27) residuals along the x = 1e-3, mix 0 spin-up run (and mix 0.3 run)
def resid(sol, x):
    Rp, Rm = [], []
    F = Fmat(x)
    for k in range(0, sol.y.shape[1], 200):
        y = sol.y[:, k]; z = y[0:4] + 1j*y[4:8]; pi = y[12:16]
        zd = SGN*1j*(slash(pi)@z); pid = F@(eta@vel(z))
        v = vel(z)
        a = np.array([np.real((zd.conj()@g0)@g[m]@z + bar(z)@g[m]@zd) for m in range(4)])
        S = spin(z)
        # third derivative: d/dtau of a, with zddot = -i (pidot slash z + pi slash zdot)
        zdd = SGN*1j*(slash(pid)@z + slash(pi)@zd)
        j = np.array([np.real((zdd.conj()@g0)@g[m]@z + 2*(zd.conj()@g0)@g[m]@zd + bar(z)@g[m]@zdd) for m in range(4)])
        m = eta@pi@v
        lor = F@(eta@v)
        Sj = S@(eta@j)
        base = np.linalg.norm(lor)
        Rp.append(np.linalg.norm(m*a - lor - Sj)/base); Rm.append(np.linalg.norm(m*a - lor + Sj)/base)
    return np.array(Rp), np.array(Rm)
Rp, Rm = resid(keep, 1e-3)
pr(f"(27) x = 1e-3, domieszka 0: R+ (m a = eF v + S j) max {Rp.max():.3e} mediana {np.median(Rp):.3e};  R- (m a = eF v - S j) max {Rm.max():.3e} mediana {np.median(Rm):.3e}")
_, _, solz, _ = run(1e-3, True, 0.3, ncyc=1)
Rp, Rm = resid(solz, 1e-3)
pr(f"(27) x = 1e-3, domieszka 0,3: R+ max {Rp.max():.3e} mediana {np.median(Rp):.3e};  R- max {Rm.max():.3e} mediana {np.median(Rm):.3e}")
open('out/bz1039.txt' if SGN < 0 else 'out/bz1039_plus.txt', 'w').write("\n".join(out) + "\n")
# non-vacuous check of vdot = +/- 4 S pi along the field run (x = 1e-3, mix 0, spin up)
z = keep.y[0:4, 20000] + 1j*keep.y[4:8, 20000]; pi = keep.y[12:16, 20000]
zd = SGN*1j*(slash(pi)@z)
vdot = np.array([np.real((zd.conj()@g0)@g[m]@z + bar(z)@g[m]@zd) for m in range(4)])
fs = 4*spin(z)@(eta@pi)
s = f"kontrola w polu (x = 1e-3, tau = T/2): |4 S pi| = {np.linalg.norm(fs):.3e}; |vdot - 4 S pi| = {np.linalg.norm(vdot-fs):.3e}; |vdot + 4 S pi| = {np.linalg.norm(vdot+fs):.3e}"
print(s); open('out/bz1039.txt' if SGN < 0 else 'out/bz1039_plus.txt', 'a').write(s + "\n")
