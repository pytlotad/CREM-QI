# Audit 1403, post hoc (not a verdict): fraction of the time-averaged |r''|^2 of a Kepler orbit in harmonics 1-3 (the RR fit keeps c0 + 3 harmonics).
import numpy as np
for e in (0.0, 0.661437827766, 0.866025403784):
    N = 1 << 16; M = np.linspace(0, 2 * np.pi, N, endpoint=False); E = M.copy()
    for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    x = np.cos(E) - e; y = np.sqrt(1 - e * e) * np.sin(E); r = np.hypot(x, y)
    Fx = np.fft.rfft(-x / r**3) / N; Fy = np.fft.rfft(-y / r**3) / N
    p = 2 * (abs(Fx[1:])**2 + abs(Fy[1:])**2)
    print('e %.6f  udzial harmonicznych 1-3 w <|r\'\'|^2>: %.5f' % (e, p[:3].sum() / p.sum()))
