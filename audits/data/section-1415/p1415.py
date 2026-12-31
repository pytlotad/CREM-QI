# Audit 1415 (prereg1415.txt): Stark shift of the hydrogen 2S torus from the classically averaged -qE.r (secular model of 1410:
# H(L, g) = H0(L) + D(L) F cos g, Sommerfeld H0 at n_r = 2 - L, planar, field in the orbit plane), level curve J = 1/2 by Newton in L
# for every g and a secant in E.  Compared with the 3-level QM shift (theory, not a reference).  LC_ALL=C python3 -B p1415.py
import math
import numpy as np
C = 137.035999; A2 = 1.0 / C ** 2; N = 2
VCM = 5.14220675e9                  # V/cm per atomic unit of field
MHZ = 6.579683920502e9              # MHz per hartree
UEV = 27.211386245988e6             # ueV per hartree
H = 6.62607015e-34; EL = 1.602176634e-19; A0 = 5.29177210903e-11
F0_PHOT = 2466062332.588; LAM = 121.567267   # engine photon S (F = 0), MHz and nm (1412)
def H0(L):
    nr = N - L; x = A2 / (nr + np.sqrt(L * L - A2)) ** 2; sq = np.sqrt(1.0 + x)
    return -C * C * x / (sq * (1.0 + sq))
def H0p(L, h=1e-4): return (H0(L + h) - H0(L - h)) / (2 * h)
def D(L): return 1.5 * N * N * np.sqrt(np.maximum(0.0, 1.0 - (L / N) ** 2))
def Dp(L): return -1.5 * L / np.sqrt(np.maximum(1e-300, 1.0 - (L / N) ** 2))
G = np.linspace(0.0, 2 * math.pi, 4097)[:-1]; COS = np.cos(G)
def Lcurve(E, F):
    L = np.full(G.size, 0.5)
    for _ in range(60):
        f = H0(L) + D(L) * F * COS - E; fp = H0p(L) + Dp(L) * F * COS
        if np.any(fp <= 0): return None
        step = f / fp; L = L - step
        if np.any(L <= 1.01 * math.sqrt(A2)) or np.any(L >= 1.999): return None
        if np.max(np.abs(step)) < 1e-15: break
    return L
def level(F):
    if F == 0.0: return 0.0
    E0 = H0(0.5); a = E0; b = E0 + 1e-3 * D(0.5) * F
    La, Lb = Lcurve(a, F), Lcurve(b, F)
    if La is None or Lb is None: return None
    ja, jb = La.mean() - 0.5, Lb.mean() - 0.5
    for _ in range(80):
        if jb == ja: break
        c = b - jb * (b - a) / (jb - ja); Lc = Lcurve(c, F)
        if Lc is None: return None
        a, ja, b, jb = b, jb, c, Lc.mean() - 0.5
        if abs(jb) < 1e-15: break
    return b - E0
def qm(Evcm):
    w = 3 * EL * A0 * Evcm * 100 / H / 1e6; Lm, FS = 1057.845, 9911.200
    M = np.array([[0, w * math.sqrt(1 / 3), w * math.sqrt(2 / 3)], [w * math.sqrt(1 / 3), -Lm, 0], [w * math.sqrt(2 / 3), 0, FS]])
    ev = np.linalg.eigvalsh(M); return float(ev[np.argmin(np.abs(ev))]), w
def E2(F, J=0.5, h=1e-3):
    q = lambda x: D(x) ** 2 / H0p(x)
    return -(F * F / 4) * (q(J + h) - q(J - h)) / (2 * h)
def mhz(x): return x * MHZ
print('Audyt 1415: przesuniecie Starka torusu 2S (J = 1/2) z klasycznie usrednionego -qE.r, model sekularny 1410')
Om = H0p(0.5); k1 = abs(Om / (A2 / 4) - 1); k1b = level(0.0) == 0.0
print('K1: Omega(1/2) = %.6e j.a., alpha^2/4 = %.6e, roznica %.2e (granica 1e-3); dE(0) = 0: %s -> %s'
      % (Om, A2 / 4, k1, k1b, 'TAK' if (k1 <= 1e-3 and k1b) else 'NIE'))
res = {}
for Ev in (25.0, 50.0, 100.0, 200.0):
    F = Ev / VCM; d = level(F); res[Ev] = d
    if d is None: print('%5.0f V/cm: krzywa J = 1/2 nie rotuje (separatrysa)' % Ev); continue
    q, w = qm(Ev); e2 = E2(F)
    print('%5.0f V/cm: F %.4e j.a.; dE_cl = %.6e j.a. = %+.4f MHz = %+.6f ueV = %+.4f fm Ly a; wzor E2 %+.4f MHz (stosunek %.5f)'
          % (Ev, F, d, mhz(d), d * UEV, -LAM * 1e6 * mhz(d) / F0_PHOT, mhz(e2), d / e2))
    print('        dE_QM (3 poziomy, teoria) %+.3f MHz = %+.4f ueV; dE_cl / dE_QM = %+.4f; |dE_cl - dE_QM| / |dE_QM| = %.3f; '
          'izotropowo (x 2/3) %+.4f MHz; chwilowe -qE.r: amplituda D(1/2) F = %.2f MHz' % (q, q / MHZ * UEV, mhz(d) / q, abs(mhz(d) - q) / abs(q),
          mhz(d) * 2 / 3, mhz(D(0.5) * F)))
ok2 = all(res[E] is not None and abs(res[E] / E2(E / VCM) - 1) <= 0.02 for E in (25.0, 50.0))
sl = math.log(res[50.0] / res[25.0]) / math.log(2.0) if (res[25.0] and res[50.0]) else float('nan')
ok2 = ok2 and abs(sl - 2) <= 0.02
print('K2: stosunki do E2 przy 25 / 50 V/cm %.5f / %.5f (granica 2 %%), nachylenie %.5f (2 +- 0,02) -> %s'
      % (res[25.0] / E2(25 / VCM), res[50.0] / E2(50 / VCM), sl, 'TAK' if ok2 else 'NIE'))
okm = all(res[E] is not None and abs(mhz(res[E]) - qm(E)[0]) > 0.5 * abs(qm(E)[0]) for E in (50.0, 100.0, 200.0))
print('H1415 (GLOWNA): %s' % ('TAK' if okm else 'NIE'))
lo, hi = 200.0, 2e4
for _ in range(50):
    m = 0.5 * (lo + hi)
    if level(m / VCM) is None: hi = m
    else: lo = m
print('Raport: krzywa J = 1/2 traci rotacje przy ~%.0f V/cm (Newton; 1410 z siatki: 3273 V/cm)' % lo)
