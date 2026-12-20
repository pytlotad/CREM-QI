# Audit 1178: can the Maslov slip pi come from the local chi field itself?  Synthetic field (no CREM): kernel G_W, weight |v| dt,
# phase = radial action phi(t) = int p_r v_r dt from pericentre (continuous, NO written jump), one closed cycle in the apsis frame
# (the frame of XROT 2).  Checks: winding of arg F along the closed loop (must be 2 pi k), reading rho = arg F - phi across the
# apocentre zone (Maslov would be a pi/2 step), coherence of passes over cycles.  Writes out/synth1178.txt.
import math, numpy as np
OUT = []
def P(t): OUT.append(t); print(t)
mu = 1836.15267343 / 1837.15267343; W = 0.5 / mu; M = 6000
P('== T (archiwum 1017): J_r 0,49377 przy SLIP 3,1026 (5 kanalow: Z, F0, F1, p-Ps, o-Ps); SLIP/2pi = %.6f; roznica %+.1e' % (3.1026 / (2 * math.pi), 0.49377 - 3.1026 / (2 * math.pi)))
res = []
for (nm, n, L) in (('2S Langera (J_r 3/2, L 1/2)', 2, 0.5), ('2P Langera (J_r 1/2, L 3/2)', 2, 1.5), ('2P1/2 wpisu 1116 (L 1)', 2, 1.0), ('1S Langera (J_r 1/2, L 1/2)', 1, 0.5)):
    a = n * n / mu; e = math.sqrt(1 - (L / n) ** 2); b = a * math.sqrt(1 - e * e); w0 = mu / n ** 3
    u = (np.arange(M) + 0.5) * 2 * math.pi / M                      # eccentric anomaly from pericentre... shift: pericentre at u = 0
    x = a * (np.cos(u) - e); y = b * np.sin(u); r = np.hypot(x, y)
    dt = (1 - e * np.cos(u)) / w0 * (2 * math.pi / M)                 # dt = (1 - e cos u) du / omega
    vx = -a * np.sin(u) * w0 / (1 - e * np.cos(u)); vy = b * np.cos(u) * w0 / (1 - e * np.cos(u)); v = np.hypot(vx, vy)
    vr = (x * vx + y * vy) / r; pr = mu * vr
    phi = np.cumsum(pr * vr * dt) - 0.5 * pr[0] * vr[0] * dt[0]       # radial action from pericentre (continuous)
    Jr = phi[-1] / (2 * math.pi)
    wgt = v * dt * np.exp(1j * phi)
    F = np.empty(M, complex)
    for k in range(0, M, 500):
        dx = x[k:k + 500, None] - x[None, :]; dy = y[k:k + 500, None] - y[None, :]
        F[k:k + 500] = (np.exp(-(dx * dx + dy * dy) / (2 * W * W)) * wgt[None, :]).sum(axis=1)
    ang = np.unwrap(np.angle(F)); wind = (ang[-1] - ang[0] + np.angle(F[0] / F[-1]) * 0) ; 
    dwrap = np.angle(F[0] / F[-1])                                     # closing step from last sample back to first
    tot = (ang[-1] - ang[0]) + dwrap; k = tot / (2 * math.pi)
    rho = np.unwrap(np.angle(F) - phi)
    ia = M // 2; sa = np.cumsum(v * dt); sa = sa - sa[ia]; zone = np.abs(sa) <= 2 * W
    jump = float(rho[zone][-1] - rho[zone][0]); step = float(np.max(np.abs(np.diff(rho[zone]))))
    res.append((nm, k, jump, step))
    P(f'== {nm}: n {n} L {L} e {e:.4f} a {a:.3f} J_r(kwadratura) {Jr:.6f}; |F| min/max {np.abs(F).min():.3e}/{np.abs(F).max():.3e}')
    P(f'   zwiniecie arg F po zamknietym cyklu / 2pi = {k:+.9f} (odl. od calkowitej {abs(k - round(k)):.1e})')
    P(f'   odczyt rho = arg F - phi w strefie apocentrum +-2W (droga): zmiana {jump:+.4f} rad, najwiekszy krok {step:.2e} rad (Maslow: pi/2 = {math.pi / 2:.4f})')
N = 200
for J, s in ((0.5, 0.0), (0.5, math.pi), (1.5, 0.0), (1.5, math.pi), (0.49377, 3.1026)):
    amp = abs(np.exp(1j * (2 * math.pi * J - s) * np.arange(N)).sum()) / N
    P(f'== spojnosc przejsc (N {N} cykli): J_r {J}, zapisany poslizg {s:.4f}: |srednia| {amp:.4f}')
okT = abs(0.49377 - 3.1026 / (2 * math.pi)) <= 1e-4
okW = all(abs(k - round(k)) <= 1e-6 for _, k, _, _ in res)
okC = all(abs(j) <= 0.3 for _, _, j, _ in res)
P(f'H1178t: {"TAK" if okT else "NIE"}'); P(f'H1178w: {"TAK" if okW else "NIE"}'); P(f'H1178c: {"TAK" if okC else "NIE"} (brak skoku pi/2 przy apocentrum)')
P(f'H1178g: {"TAK -- poslizg pi nie wynika z lokalnego pola" if okT and okW else "NIE"}')
open('out/synth1178.txt', 'w').write('\n'.join(OUT) + '\n')
