# Audit 1410: hydrogen 2S torus (n 2, L 1/2) in a static electric field -- Stark precession against the Sommerfeld apsidal precession and
# the engine's photon threshold |L| >= hbar (mode m = +1 only at |L| >= hbar).  Offline secular model as in 1394 with n = 2 (atomic units,
# mu = 1, planar, field in the orbit plane):  H(L, g) = H0(L) + D(L) F cos g,  D(L) = (3/2) n^2 sqrt(1 - L^2/n^2),
# H0 = Sommerfeld at n_r = n - L;  dL/dt = D F sin g,  dg/dt = H0'(L) + D'(L) F cos g.
# Variant A (main): adiabatic entry -> level curve with J = (1/2pi) oint L dg = 1/2.  Variant N: sudden start L = 1/2, g0 uniform.
import math, itertools, sys
import numpy as np
C = 137.035999; A2 = 1.0 / C ** 2; N = 2
VCM = 5.14220675e9          # V/cm per atomic unit of field
TAU = 2.4188843265857e-17   # s per atomic unit of time
G2p = 1.0 / 1.600e-9        # s^-1 (Bickel, Goodman 1966)

def H0(L):
    nr = N - L
    x = A2 / (nr + np.sqrt(L * L - A2)) ** 2
    sq = np.sqrt(1.0 + x)
    return -C * C * x / (sq * (1.0 + sq))     # = c^2 (1/sqrt(1+x) - 1) without cancellation
def H0p(L, h=1e-6):
    return (H0(L + h) - H0(L - h)) / (2 * h)
def D(L):
    return 1.5 * N * N * np.sqrt(np.maximum(0.0, 1.0 - (L / N) ** 2))
def Dp(L):
    return -1.5 * L / np.sqrt(np.maximum(1e-300, 1.0 - (L / N) ** 2))
def Hf(L, g, F):
    return H0(L) + D(L) * F * np.cos(g)

LGRID = np.linspace(0.02, 1.98, 3921)
GS = np.linspace(0.0, 2 * math.pi, 721)[:-1]
H0G = H0(LGRID); DG = D(LGRID); COSG = np.cos(GS)
def curve(E, F):
    """branch connected to small L: lowest upward crossing of H(L, g) = E for every g (linear interpolation on the L grid);
    None if some g has no crossing or the branch jumps (separatrix -- not rotating)"""
    v = H0G[None, :] + DG[None, :] * F * COSG[:, None] - E
    up = (v[:, :-1] < 0) & (v[:, 1:] >= 0)
    has = up.any(axis=1)
    if not has.all(): return None
    i = up.argmax(axis=1); r = np.arange(GS.size)
    a, b = v[r, i], v[r, i + 1]
    Ls = LGRID[i] + (LGRID[i + 1] - LGRID[i]) * (-a) / (b - a)
    if np.max(np.abs(np.diff(np.append(Ls, Ls[0])))) > 0.05: return None
    return Ls

def curve_J(F):
    """level curve with J = 1/2 (variant A); returns (Ls, E) or (None, None)"""
    if F == 0.0: return np.full(GS.size, 0.5), H0(0.5)
    lo = H0(0.5) - 1.2 * D(0.5) * F; hi = H0(0.5) + 1.2 * D(0.5) * F
    cl, ch = curve(lo, F), curve(hi, F)
    if cl is None or ch is None: return None, None
    if not (cl.mean() <= 0.5 <= ch.mean()): return None, None
    for _ in range(60):
        m = 0.5 * (lo + hi); cm = curve(m, F)
        if cm is None: return None, None
        if cm.mean() < 0.5: lo = m
        else: hi = m
    E = 0.5 * (lo + hi)
    return curve(E, F), E

def frac_A(F):
    Ls, E = curve_J(F)
    if Ls is None: return None, None
    gd = H0p(Ls) + Dp(Ls) * F * np.cos(GS)
    if np.any(gd <= 0): return None, None
    w = 1.0 / gd
    return float(w[Ls >= 1.0].sum() / w.sum()), float(Ls.max())

def rhs(L, g, F):
    return D(L) * F * np.sin(g), H0p(L) + Dp(L) * F * np.cos(g)
def run_ode(Fmax, ramp_periods, hold_periods, g0, per_period=2000):
    P = 2 * math.pi / float(H0p(0.5))
    Tr = ramp_periods * P; Th = hold_periods * P; dt = P / per_period
    L = np.full(g0.size, 0.5); g = g0.copy(); t = 0.0; above = np.zeros(g0.size); n_hold = 0; Lmax = np.full(g0.size, 0.5)
    nsteps = int(round((Tr + Th) / dt))
    for k in range(nsteps):
        def Fat(tt): return Fmax * min(1.0, tt / Tr) if Tr > 0 else Fmax
        F1 = Fat(t); F2 = Fat(t + dt / 2); F3 = Fat(t + dt)
        k1 = rhs(L, g, F1)
        k2 = rhs(L + dt / 2 * k1[0], g + dt / 2 * k1[1], F2)
        k3 = rhs(L + dt / 2 * k2[0], g + dt / 2 * k2[1], F2)
        k4 = rhs(L + dt * k3[0], g + dt * k3[1], F3)
        L = L + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        g = g + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        L = np.clip(L, 0.02, 1.98)
        t += dt
        if t > Tr:
            above += (L >= 1.0); n_hold += 1; Lmax = np.maximum(Lmax, L)
    return above / max(1, n_hold), Lmax

out = []
Om = float(H0p(0.5)); Om_s = A2 / (2 * N ** 3 * 0.25)
out.append('Omega(1/2) = %.6e j.a. (Sommerfeld alpha^2/4 = %.6e; stosunek %.6f); okres precesji %.4e j.a. = %.3f ps'
           % (Om, Om_s, Om / Om_s, 2 * math.pi / Om, 2 * math.pi / Om * TAU * 1e12))
gap = float(H0(1.0) - H0(0.5))
FthN = gap / float(D(0.5) + D(1.0))
out.append('luka H0(1) - H0(1/2) = %.6e j.a.; F_th N (granica energetyczna, pole w plaszczyznie, g0 = 0) = %.4e j.a. = %.1f V/cm'
           % (gap, FthN, FthN * VCM))
# threshold A by bisection on F (max L of the J = 1/2 curve reaches 1)
def maxL_A(F):
    Ls, E = curve_J(F)
    return None if Ls is None else float(Ls.max())
lo, hi = 1e-10, 1e-4
mh = maxL_A(hi)
out.append('A: max L przy F = %.1e V/cm: %s' % (hi * VCM, 'separatrysa' if mh is None else '%.4f' % mh))
for _ in range(50):
    m = math.sqrt(lo * hi); mm = maxL_A(m)
    if mm is None or mm >= 1.0: hi = m
    else: lo = m
FthA = hi; sepA = maxL_A(hi) is None
out.append('A: F_th = %.4e j.a. = %.1f V/cm (%s)' % (FthA, FthA * VCM, 'na separatrysie -- krzywa J = 1/2 traci rotacje zanim dojdzie do L = 1' if sepA else 'krzywa rotujaca'))
# scan
FL = [25.0, 100.0, 250.0, 1e3, 3e3, 1e4]
uu, ww = np.polynomial.legendre.leggauss(40); uu = 0.5 * (uu + 1); ww = 0.5 * ww
EA0 = 1.602176634e-19 * 0.529177210903e-10 * 100.0 / 1.054571817e-34
dL = 2 * math.pi * 1057.845e6; dFS = 2 * math.pi * 9911.200e6
def bethe_lamb(F):   # 1408, z2 = 9 (theory, not reference)
    w = EA0 * F
    return G2p * w * w * ((9 / 3.0) / (dL ** 2 + G2p ** 2 / 4) + (2 * 9 / 3.0) / (dFS ** 2 + G2p ** 2 / 4))
g0 = np.linspace(0, 2 * math.pi, 65)[:-1]
fA_cache = {}
def fA(Fvcm):
    if Fvcm not in fA_cache: fA_cache[Fvcm] = frac_A(Fvcm / VCM)
    return fA_cache[Fvcm]
rows = []
for Fv in FL:
    f, Lm = fA(Fv)
    iso = 0.0; isoflag = ''
    for u, wt in zip(uu, ww):
        fi, _ = frac_A(Fv * math.sqrt(1 - u * u) / VCM)
        if fi is None: isoflag = ' (czesc orientacji na separatrysie, liczona jako 0)'; fi = 0.0
        iso += wt * fi
    fN, LmN = run_ode(Fv / VCM, 0, 20, g0)
    rows.append((Fv, f, Lm, iso, float(fN.mean()), float(LmN.max())))
    out.append('F %8.1f V/cm: A f = %s, max L = %s; izotropowo f = %.4e%s; N f = %.4e, max L = %.4f; G_A = %s s^-1; Bethe-Lamb (teoria) %.3e s^-1'
               % (Fv, 'separatrysa' if f is None else '%.4e' % f, '-' if Lm is None else '%.4f' % Lm, iso, isoflag, fN.mean(), LmN.max(),
                  '-' if f is None else '%.3e' % (G2p * f), bethe_lamb(Fv)))
    sys.stdout.flush()
# box survival, variant A in plane (most favourable); separatrix -> treat as f = 1 (most favourable to quenching)
box = list(itertools.product((0.1, 1.0), (0.1, 2.0), (4e5, 1.6e6)))
surv = []
for gap_cm, l, v in box:
    Fv = 25.0 / gap_cm
    f, _ = frac_A(Fv / VCM)
    if f is None: f = 1.0
    surv.append(math.exp(-G2p * f * l / v))
out.append('przezywalnosc w pudle (A, pole w plaszczyznie): min %.9f  max %.9f' % (min(surv), max(surv)))
# control: ramp at the smallest scan field above threshold with a rotating J = 1/2 curve and f > 0
ctl = None
for Fv, f, Lm, iso, fN, LmN in rows:
    if f is not None and f > 0 and Fv < 1e5: ctl = (Fv, f); break
if ctl:
    fr, _ = run_ode(ctl[0] / VCM, 200, 20, g0)
    rel = abs(fr.mean() - ctl[1]) / ctl[1]
    out.append('rampa przy F %.1f V/cm: f = %.4e wobec A %.4e (wzgl. %.3f)' % (ctl[0], fr.mean(), ctl[1], rel))
else:
    rel = None; out.append('rampa: brak pola z rotujaca krzywa i f > 0 w skanie -- kontrola rampy nie wykonana')
out.append('H1410 (GLOWNA: min przezywalnosci > 0,9 -- brak gaszenia przy polach Lamba): %s' % ('TAK' if min(surv) > 0.9 else 'NIE'))
out.append('H1410p (F_th A > 250 V/cm): %s' % ('TAK' if FthA * VCM > 250 else 'NIE'))
okO = abs(Om / Om_s - 1) <= 0.01; okR = (rel is not None and rel <= 0.10)
out.append('H1410k (Omega do 1 %%: %s; rampa do 10 %%: %s): %s' % (okO, okR if rel is not None else 'nie wykonana', 'TAK' if okO and (rel is None or okR) else 'NIE'))
out.append('kanaly: wodor F = 0 = F = 1 z konstrukcji (model bez spinu); p-Ps / o-Ps nie liczone (brak pomiaru gaszenia)')
print('\n'.join(out))
