# Audit 1416 (prereg1416.txt): Stark shift of the hydrogen 2S1/2 torus in a classical 3D secular model with electron spin:
# H = E_D(k) + dL w(|L|) - (3/2) n F.a,  k = |L| + Lhat.S  (Sommerfeld-Dirac), adiabatic switch-on of F, isotropic average.
# Control: spinless H = E_D(|L|) - (3/2) n F.a.  Strang splitting of exact flows (prereg amendment 10:19:57).
# LC_ALL=C python3 -B p1416.py
import math, sys, time
import numpy as np
C = 137.035999; A2 = 1.0 / C ** 2; N = 2
VCM = 5.14220675e9; MHZ = 6.579683920502e9; UEV = 27.211386245988e6
TAU = 2.4188843265857e-17
LAMB = 1057.8341 / MHZ            # engine 2S-2P1/2 (p1411), hartree
LAM = 121.567267; F0P = 2466062332.588
def ED(k):
    x = A2 / (N - k + np.sqrt(k * k - A2)) ** 2; sq = np.sqrt(1.0 + x)
    return -C * C * x / (sq * (1.0 + sq))
def EDp(k, h=1e-20):   # complex step
    kk = k + 1j * h
    x = A2 / (N - kk + np.sqrt(kk * kk - A2)) ** 2; sq = np.sqrt(1.0 + x)
    return (-C * C * x / (sq * (1.0 + sq))).imag / h
OM = EDp(np.array(1.0)); PER = 2 * math.pi / float(OM); DT = PER / 100
def dot(u, v): return np.einsum('ij,ij->i', u, v)
def model(spin, wclip=True):
    def w(Ln):
        v = 1.5 - Ln
        return np.clip(v, 0.0, 1.0) if wclip else v
    def wp(Ln):
        return np.where((Ln > 0.5) & (Ln < 1.5), -1.0, 0.0) if wclip else -np.ones_like(Ln)
    def ham(L, a, S, F):
        Ln = np.linalg.norm(L, axis=1)
        if not spin: return ED(Ln) - 1.5 * N * F * a[:, 2]
        k = Ln + dot(L, S) / Ln
        return ED(k) + LAMB * w(Ln) - 1.5 * N * F * a[:, 2]
    def rates(L, S):
        """exact H0 flow parameters: omega_J (rotation of L, S, a about J) and omega_a (a about L in the co-rotating frame)"""
        Ln = np.linalg.norm(L, axis=1)
        if not spin: return np.zeros_like(Ln), EDp(Ln)
        p = dot(L, S); k = Ln + p / Ln; d = EDp(k)
        dHdl = d * (1.0 - p / Ln ** 2) + LAMB * wp(Ln); dHdp = d / Ln
        return dHdp, dHdl - dHdp * Ln
    return ham, rates
def init(M, seed=1416):
    rng = np.random.default_rng(seed)
    q = rng.normal(size=(M, 4)); q /= np.linalg.norm(q, axis=1)[:, None]
    w_, x, y, z = q.T
    R = np.stack([np.stack([1 - 2 * (y * y + z * z), 2 * (x * y - z * w_), 2 * (x * z + y * w_)], -1),
                  np.stack([2 * (x * y + z * w_), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w_)], -1),
                  np.stack([2 * (x * z - y * w_), 2 * (y * z + x * w_), 1 - 2 * (x * x + y * y)], -1)], 1)
    Lh = R[:, :, 2]; ah = R[:, :, 0]
    return 0.5 * Lh, math.sqrt(N * N - 0.25) * ah, 0.5 * Lh
def run(spin, Fvcm, Tns=30.0, hold=5.0, M=256, wclip=True):
    ham, rates = model(spin, wclip)
    L, a, S = init(M); F0 = Fvcm / VCM
    T = Tns * 1e-9 / TAU; Th = hold * 1e-9 / TAU
    nr = int(math.ceil(T / DT)); nh = int(math.ceil(Th / DT))
    H0v = ham(L, a, S, 0.0); acc = np.zeros(M); maxL = np.zeros(M); fr = np.zeros(M)
    def Fat(t): return F0 * math.sin(0.5 * math.pi * min(1.0, t / T)) ** 2
    def rot(v, ax, ang):   # Rodrigues, ax unit (M,3), ang (M,)
        c = np.cos(ang)[:, None]; s_ = np.sin(ang)[:, None]
        return v * c + np.cross(ax, v) * s_ + ax * dot(ax, v)[:, None] * (1 - c)
    zh = np.zeros((M, 3)); zh[:, 2] = 1.0
    def fstep(L, a, F, h):
        cc = 1.5 * N * F
        Jp = rot(0.5 * (L + a), zh, np.full(M, -cc * h)); Jm = rot(0.5 * (L - a), zh, np.full(M, cc * h))
        return Jp + Jm, Jp - Jm
    for i in range(nr + nh):
        t = i * DT
        L, a = fstep(L, a, Fat(t + 0.25 * DT), 0.5 * DT)
        wJ, wa = rates(L, S)
        Lh = L / np.linalg.norm(L, axis=1)[:, None]
        a = rot(a, Lh, wa * DT)
        if spin:
            J = L + S; Jn = np.linalg.norm(J, axis=1); Jh = J / Jn[:, None]; ang = wJ * Jn * DT
            L = rot(L, Jh, ang); S = rot(S, Jh, ang); a = rot(a, Jh, ang)
        L, a = fstep(L, a, Fat(t + 0.75 * DT), 0.5 * DT)
        if i + 1 > nr:
            acc += ham(L, a, S, F0); Ln = np.linalg.norm(L, axis=1); maxL = np.maximum(maxL, Ln); fr += (Ln >= 1.0)
    dE = acc / nh - H0v
    cons = max(np.max(np.abs(dot(L, L) + dot(a, a) - N * N)), np.max(np.abs(dot(L, a))), np.max(np.abs(np.linalg.norm(S, axis=1) - 0.5)) if spin else 0.0)
    return dE, cons, maxL, fr / nh
def qm(Ev):
    h = 6.62607015e-34; e = 1.602176634e-19; a0 = 5.29177210903e-11
    w = 3 * e * a0 * Ev * 100 / h / 1e6; Lm, FS = 1057.845, 9911.200
    Mx = np.array([[0, w * math.sqrt(1 / 3), w * math.sqrt(2 / 3)], [w * math.sqrt(1 / 3), -Lm, 0], [w * math.sqrt(2 / 3), 0, FS]])
    ev = np.linalg.eigvalsh(Mx); return float(ev[np.argmin(np.abs(ev))])
def rep(tag, dE, cons, maxL, fr, Ev=None):
    m = dE.mean() * MHZ; s = dE.std() * MHZ / math.sqrt(dE.size)
    t = '%s: dE = %+.4f MHz (sem %.4f; rozrzut orientacji %.3f MHz; min %+.3f max %+.3f) = %+.5f ueV = %+.4f fm Ly a; wiezy %.1e; max|L| %.4f; ulamek |L|>=1 %.4f' % (
        tag, m, s, dE.std() * MHZ, dE.min() * MHZ, dE.max() * MHZ, dE.mean() * UEV, -LAM * 1e6 * m / F0P, cons, maxL.max(), fr.mean())
    if Ev: t += '; QM %+.3f MHz, stosunek %+.4f' % (qm(Ev), m / qm(Ev))
    print(t); sys.stdout.flush(); return m
print('Audyt 1416; Omega_k(1) = dE_D/dk = %.6e j.a. (%.3f GHz), krok %.1f j.a., Lamb silnika %.4f MHz' % (OM, OM * MHZ / 1e3 / (2 * math.pi) * 2 * math.pi, DT, LAMB * MHZ))
t0 = time.time()
r = run(True, 0.0); d0 = rep('K3 spin F = 0', *r)
r = run(False, 50.0); k1 = rep('K1 bez spinu 50 V/cm', *r)
res = {}
for Ev in (50.0, 100.0, 200.0):
    r = run(True, Ev); res[Ev] = rep('spin %.0f V/cm (T 30 ns)' % Ev, *r, Ev=Ev); cons = r[1]
r = run(True, 50.0, Tns=60.0); k2 = rep('K2 spin 50 V/cm (T 60 ns)', *r, Ev=50.0)
ok1 = abs(k1 / (-1.4719 * 2 / 3) - 1) <= 0.15
ok2 = abs(k2 / res[50.0] - 1) <= 0.05
ok3 = abs(d0) < 0.01 * abs(res[50.0]) and cons < 1e-8
print('K1: %+.4f wobec -0,9813 MHz -> %s' % (k1, 'TAK' if ok1 else 'NIE'))
print('K2: 60 / 30 ns = %.4f -> %s' % (k2 / res[50.0], 'TAK' if ok2 else 'NIE'))
print('K3: dryf F = 0 %+.2e MHz, wiezy %.1e -> %s' % (d0, cons, 'TAK' if ok3 else 'NIE'))
okm = all(abs(res[E] - qm(E)) <= 0.5 * abs(qm(E)) for E in (50.0, 100.0))
oks = all(res[E] > 0 for E in (50.0, 100.0))
print('H1416 (GLOWNA): %s' % ('TAK' if okm else 'NIE'))
print('H1416s: %s' % ('TAK' if oks else 'NIE'))
print('czas %.0f s' % (time.time() - t0))
if len(sys.argv) > 1 and sys.argv[1] == 'post':
    r = run(True, 50.0, wclip=False); rep('PO FAKCIE spin 50 V/cm, w bez obciecia', *r, Ev=50.0)
