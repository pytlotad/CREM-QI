# Audit 1123 (= synth1122.py, neighbours queried point by point to bound memory; math unchanged).  Audit 1122: Cap(W) of the chi force from a SYNTHETIC field on the exact Kepler orbit (no CREM runs).  python3 -B synth1122.py W [W ...]  [env N, L, ECC]
# Field (as local1107 writes chi, apsis frame, steady coherent lock -> one cycle suffices, overall factor irrelevant for the force):
#   chi(x) = sum_k |v_k| dt / (sqrt(2 pi) W) exp(-|x - r_k|^2 / 2 W^2) e^{i phi_r(t_k)},  cut |x - r_k| <= 3 W  (continuous, no grid).
# Clock phi_r: d phi_r / dt = p_r v_r (RCLK 1) + spin term (assumed ~ 1/r^3, normalised so that the cycle total is 0, as dpr ~ 0 in 1120), -pi/2 at each turning point (MAS 1).
# Force (FORM 1): F = -U0 grad cos(arg chi(r) - phi_p), phi_p = phi_r - D0 (uniform lag D0); CHIP: minus the component along v; CHIR: minus Cb e, e = n - (n.v^) v^,
#   Cb = (cycle integral F.n) / (cycle integral e.n).  Torque N = (r x F)_z, cycle mean.  thch = arg of the cycle (time) mean of the unit phasor chi e^{-i phi_p} / |chi|.
# Cap(W) = |<N>| / |sin thch| at the D0 where sin thch = 0.5 (sign giving N < 0, as in the runs), U0 = 1.  Also map: share of |<N>| within +-a of apocentre, th80.
import sys, os, math, numpy as np
from scipy.spatial import cKDTree
M1 = 1836.15267343; mu = M1 / (M1 + 1); n = float(os.environ.get('N', 2)); L = float(os.environ.get('L', 1)); e = float(os.environ.get('ECC', math.sqrt(max(0, 1 - (L / n) ** 2))))
a = n * n / mu; T = 2 * math.pi * math.sqrt(mu * a ** 3); dt = 0.0025; t = np.arange(0, T, dt); Mn = 2 * math.pi * t / T
E = Mn.copy()
for _ in range(60): E = E - (E - e * np.sin(E) - Mn) / (1 - e * np.cos(E))
b = a * math.sqrt(1 - e * e); x = a * (np.cos(E) - e); y = b * np.sin(E); Ed = (2 * math.pi / T) / (1 - e * np.cos(E)); vx = -a * np.sin(E) * Ed; vy = b * np.cos(E) * Ed
r = np.hypot(x, y); vr = (x * vx + y * vy) / r; v = np.hypot(vx, vy)
rad = mu * vr * vr; sp = 1 / r ** 3; jumps = 2 * (math.pi / 2) if e > 0 else 0.0
sp *= -(np.sum(rad) * dt - jumps) / (np.sum(sp) * dt)                     # cycle total of the clock = 0 (coherent lock)
ph = np.concatenate([[0.0], np.cumsum((rad + sp)[:-1] * dt)])
if e > 0: ph = ph - (math.pi / 2) * (t >= T / 2)                          # apocentre jump; pericentre jump at t = 0 / T (cycle boundary)
pts = np.c_[x, y]; tree = cKDTree(pts)
def field(W):
    g = 1 / (math.sqrt(2 * math.pi) * W); w = v * dt * g; f = np.zeros(len(t), complex); fx = np.zeros(len(t), complex); fy = np.zeros(len(t), complex)
    for i in range(len(t)):
        js = tree.query_ball_point(pts[i], 3 * W)
        js = np.asarray(js); dx = x[i] - x[js]; dy = y[i] - y[js]; k = w[js] * np.exp(-(dx * dx + dy * dy) / (2 * W * W)) * np.exp(1j * ph[js])
        f[i] = k.sum(); fx[i] = (k * (-dx / (W * W))).sum(); fy[i] = (k * (-dy / (W * W))).sum()
    return f, fx, fy
def torque(f, fx, fy, D0):
    phip = ph - D0; ep = np.exp(-1j * phip); m = np.abs(f); u = f * ep / m; c = u.real
    gx = ((fx * ep).real - c * (np.conj(u) * fx * ep).real) / m; gy = ((fy * ep).real - c * (np.conj(u) * fy * ep).real) / m
    Fx, Fy = -gx, -gy; vh = np.c_[vx, vy] / v[:, None]; pv = Fx * vh[:, 0] + Fy * vh[:, 1]; Fx = Fx - pv * vh[:, 0]; Fy = Fy - pv * vh[:, 1]
    nx, ny = x / r, y / r; nv = nx * vh[:, 0] + ny * vh[:, 1]; ex = nx - nv * vh[:, 0]; ey = ny - nv * vh[:, 1]
    Cb = np.sum(Fx * nx + Fy * ny) / np.sum(ex * nx + ey * ny); Fx = Fx - Cb * ex; Fy = Fy - Cb * ey
    N = x * Fy - y * Fx; th = np.angle(np.mean(u)); return N, float(np.mean(N)), th
for W in [float(s) for s in sys.argv[1:]]:
    f, fx, fy = field(W); D = np.linspace(-math.pi, math.pi, 721); res = [torque(f, fx, fy, d)[1:] for d in D]; Nm = np.array([q[0] for q in res]); th = np.array([q[1] for q in res])
    print(f"W {W}: n {n} L {L} e {e:.4f} T {T:.3f}; max |<N>| {np.max(np.abs(Nm)):.4e}; <N> przy D0 = 0: {Nm[360]:+.4e}, thch {th[360]:+.4f}")
    ok = np.where((Nm < 0) & (np.sin(th) > 0))[0]
    if len(ok) == 0: print("   brak galezi N < 0 przy sin thch > 0"); continue
    i = ok[np.argmin(np.abs(np.sin(th[ok]) - .5))]; cap = abs(Nm[i]) / abs(math.sin(th[i]))
    N, _, _ = torque(f, fx, fy, D[i]); ang = np.arctan2(y, x); da = math.pi - np.abs(ang); o = np.argsort(da); cum = np.cumsum(N[o]) / N.sum(); th80 = math.degrees(da[o][np.argmax(cum >= .8)])
    apo = N[da <= math.pi / 4].sum() / N.sum()
    print(f"   D0 {D[i]:+.4f}: sin thch {math.sin(th[i]):.3f}, <N> {Nm[i]:+.4e}; Cap {cap:.4f}; apocentrum +-45 st. {apo:.3f}; th80 {th80:.2f} st.; Cap / |<N>|max {cap / np.max(np.abs(Nm)):.3f}")
