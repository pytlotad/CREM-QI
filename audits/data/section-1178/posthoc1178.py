# Post hoc (after synth1178 results): where along the cycle does rho = arg F - phi lose the fractional part 2 pi J_r - 2 pi k?
import math, numpy as np
mu = 1836.15267343 / 1837.15267343; W = 0.5 / mu; M = 6000; OUT = []
def P(t): OUT.append(t); print(t)
for (nm, n, L) in (('2S', 2, 0.5), ('2P', 2, 1.5), ('2P1/2-1116', 2, 1.0), ('1S', 1, 0.5)):
    a = n * n / mu; e = math.sqrt(1 - (L / n) ** 2); b = a * math.sqrt(1 - e * e); w0 = mu / n ** 3
    u = (np.arange(M) + 0.5) * 2 * math.pi / M
    x = a * (np.cos(u) - e); y = b * np.sin(u); r = np.hypot(x, y)
    dt = (1 - e * np.cos(u)) / w0 * (2 * math.pi / M)
    vx = -a * np.sin(u) * w0 / (1 - e * np.cos(u)); vy = b * np.cos(u) * w0 / (1 - e * np.cos(u)); v = np.hypot(vx, vy)
    vr = (x * vx + y * vy) / r; pr = mu * vr
    phi = np.cumsum(pr * vr * dt) - 0.5 * pr[0] * vr[0] * dt[0]
    wgt = v * dt * np.exp(1j * phi); F = np.empty(M, complex)
    for k in range(0, M, 500):
        dx = x[k:k + 500, None] - x[None, :]; dy = y[k:k + 500, None] - y[None, :]
        F[k:k + 500] = (np.exp(-(dx * dx + dy * dy) / (2 * W * W)) * wgt[None, :]).sum(axis=1)
    rho = np.unwrap(np.angle(F) - phi); tot = rho[-1] - rho[0]
    d = np.diff(rho); half = np.abs(np.cumsum(d) - np.cumsum(d)[-1] / 2)
    # zone carrying 80% of the change: smallest window around the max of |d| smoothed
    i0 = int(np.argmax(np.abs(np.convolve(d, np.ones(60), 'same'))))
    P(f'{nm}: zmiana rho po cyklu {tot:+.4f} rad (= {tot / math.pi:+.4f} pi); najwiekszy krok przy u = {math.degrees(u[i0]):.1f} deg '
      f'(0 = perycentrum, 180 = apocentrum), r = {r[i0]:.3f} (r_per {a * (1 - e):.3f}, r_apo {a * (1 + e):.3f}); |F| tam {abs(F[i0]):.3e}')
    for lo, hi, lab in ((-30, 30, 'perycentrum +-30'), (150, 210, 'apocentrum +-30')):
        deg = np.degrees(u[:-1]); m = (deg >= lo % 360) & (deg <= hi % 360) if lo >= 0 else (deg <= hi) | (deg >= 360 + lo)
        P(f'   udzial {lab} deg: {d[m].sum():+.4f} rad')
open('out/posthoc1178.txt', 'w').write('\n'.join(OUT) + '\n')
