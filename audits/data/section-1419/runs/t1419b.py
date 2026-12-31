import numpy as np
e = 0.866025403784; a = 2.0; T = 4*np.pi
def orbit(t):
    M = 2*np.pi*t/T; E = M.copy()
    for _ in range(80): E = E - (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
    return a*(np.cos(E) - e), a*np.sqrt(1-e*e)*np.sin(E)
tt = np.linspace(0, T, 400001); x, y = orbit(tt); r = np.hypot(x, y)
# exact r'' = -GM r / r^3 with GM from Kepler: GM = a^3 (2pi/T)^2
GM = a**3*(2*np.pi/T)**2; ref = np.mean(GM**2/r**4)
rng = np.random.default_rng(2)
for N in (256, 512, 1024, 2048):
  for K, deg in ((5, 2), (7, 4), (9, 4)):
    for jit in (0.0, 0.2):
        ts = np.arange(-K, 3*N)*T/N + jit*T/N*rng.random(3*N+K); xs, ys = orbit(ts)
        P = []; dts = []
        for i in range(K, len(ts)-1):
            sl = slice(i-K+1, i+1); c = ts[i-(K-1)//2]           # centred on lag (K-1)/2
            px = np.polyfit(ts[sl]-c, xs[sl], deg); py = np.polyfit(ts[sl]-c, ys[sl], deg)
            P.append((2*px[-3])**2 + (2*py[-3])**2); dts.append(ts[i+1]-ts[i])
        P = np.array(P); dts = np.array(dts)
        print('N %4d K %d deg %d jit %.1f: <|d"|^2>/ref %.5f' % (N, K, deg, jit, (P*dts).sum()/dts.sum()/ref))
