# Audit 1021: P3 spin precession omega_P v^ added to Larmor precession in a Penning trap (uniform B along z, omega_c = 1).
# Lab frame: ds/dt = (omega_s z + omega_P v^(t)) x s, v^ = (cos t, sin t, 0), omega_s = 1 + a_e.  Rotating frame (angle t about z):
# s' precesses about Omega' = (omega_P, 0, a_e) with |Omega'| = sqrt(a_e^2 + omega_P^2) = measured anomaly frequency.
import math
AE = 1.00115965218073 - 1.0          # Hanneke, Fogwell, Gabrielse, PRL 100, 120801 (2008): g/2 = 1.001 159 652 180 73 (28)
SIG = 0.28e-12; GATE = 3 * SIG
def cross(a, b): return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
def rot(axis, ang, v):                # Rodrigues
    n = math.sqrt(sum(x*x for x in axis)); k = tuple(x / n for x in axis); c, s = math.cos(ang), math.sin(ang)
    kv = cross(k, v); kd = sum(k[i]*v[i] for i in range(3))
    return tuple(v[i]*c + kv[i]*s + k[i]*kd*(1-c) for i in range(3))
def lab(wP, Tend, N):
    h = Tend / N; s = (0.0, 0.0, 1.0); t = 0.0
    def f(t, s): return cross((wP*math.cos(t), wP*math.sin(t), 1 + AE), s)
    for _ in range(N):
        k1 = f(t, s); k2 = f(t+h/2, tuple(s[i]+h/2*k1[i] for i in range(3))); k3 = f(t+h/2, tuple(s[i]+h/2*k2[i] for i in range(3)))
        k4 = f(t+h, tuple(s[i]+h*k3[i] for i in range(3))); s = tuple(s[i]+h/6*(k1[i]+2*k2[i]+2*k3[i]+k4[i]) for i in range(3)); t += h
    return s
print('=== H1021r: lab RK4 vs analytic rotation in the rotating frame (50 cyclotron periods) ===')
ok = True; Tend = 50 * 2 * math.pi
for wP in (1e-4, 1e-2, 1.0, 3.0):
    N = int(4000 * 50 * max(1, wP))
    sl = lab(wP, Tend, N)
    sr = rot((wP, 0.0, AE), math.sqrt(AE*AE + wP*wP) * Tend, (0.0, 0.0, 1.0))   # rotating-frame solution
    sa = rot((0.0, 0.0, 1.0), Tend, sr)                                          # back to lab
    err = max(abs(sl[i] - sa[i]) for i in range(3)); ok &= err <= 1e-9
    print('  omega_P/omega_c %-6g: max |s_lab - s_analytic| %.2e' % (wP, err))
print('H1021r: %s' % ('TAK' if ok else 'NIE'))
print('=== H1021g (GLOWNA): delta(g/2) = (sqrt(a^2 + wP^2) - a) / 1, wP = (2n + 1) omega_c ===')
for n in (0, 1):
    wP = 2 * n + 1; d = math.sqrt(AE*AE + wP*wP) - AE
    print('  n %d: omega_P/omega_c %d, omega_a\'/omega_c %.9f (pomiar a_e %.12e), delta(g/2) %.9f = %.2e x bramka, %.2e sigma' % (n, wP, math.sqrt(AE*AE+wP*wP), AE, d, d / GATE, d / SIG))
d0 = math.sqrt(AE*AE + 1) - AE
print('H1021g (GLOWNA): %s' % ('TAK' if abs(d0) <= GATE else 'NIE'))
print('=== H1021b (raport): granica z bramki 8,4e-13 ===')
wmax = math.sqrt((AE + GATE)**2 - AE*AE)
print('  omega_P/omega_c <= %.3e  ->  m v^2 <= %.3e hbar omega_c  (E_kin <= %.3e hbar omega_c; stan podstawowy 0,5)' % (wmax, wmax, wmax / 2))
print('=== H1021m (raport): kat osi kwantowania spinu od z, n = 0 ===')
print('  atan(omega_P / omega_a) = %.4f deg; <s_z> po usrednieniu po precesji = cos^2 kata = %.3e' % (math.degrees(math.atan(1 / AE)), (AE*AE)/(AE*AE+1)))
print('=== H1021h (raport): atomy, klasyczna srednia <m v^2> z wirialu ===')
hbar = 6.582119569e-16  # eV s
for name, mv2, hfs in (('wodor 1S (F = 0 / F = 1), elektron', 2 * 13.6057, 1420.405751768e6), ('Ps 1S (p-Ps / o-Ps), kazda czastka', 6.8028, 203.39e9)):
    w = mv2 / hbar; print('  %s: omega_P = %.2e rad/s, rozszczepienie nadsubtelne 2 pi nu = %.2e rad/s, stosunek %.1e' % (name, w, 2*math.pi*hfs, w / (2*math.pi*hfs)))
