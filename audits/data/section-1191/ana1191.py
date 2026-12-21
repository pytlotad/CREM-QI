# Audit 1191: why o-Ps (S = 1) cannot convert into two waves -- which part is classical.  numpy only, no runs.  python3 -B ana1191.py
# R1: classical angular momentum / energy of a circularly polarized Gaussian beam (paraxial, Gaussian units, c = 1, omega = k): omega J_z / E -> h.
# R2: two back-to-back waves (momentum zero, equal energy): J_z = (h1 - h2) x (E/omega per wave); with E = hbar omega per wave J_z in {0, +-2}.
# R3: rotation R_y(pi) on the two-wave configuration with h1 = h2 (J_z = 0): classical amplitudes (a1, a2) free -> eigenvalues of the 2x2 mode map;
#     one quantum per mode (Fock |1,1>) -> eigenvalue = permanent of the map.  A state |J, M = 0> has R_y(pi) eigenvalue P_J(-1) = (-1)^J.
import os, numpy as np
OUT = []
def P(t): OUT.append(t); print(t, flush=True)
P('== R1: klasyczna wiazka kolowa, omega J_z / E (Beth 1936: moment pedu swiatla mierzony) ==')
def beam(h, kw, n=801):
    k = 1.0; w = kw / k; L = 4 * w; x = np.linspace(-L, L, n); X, Y = np.meshgrid(x, x, indexing='ij'); d = x[1] - x[0]
    u = np.exp(-(X**2 + Y**2) / w**2); Ex = u / np.sqrt(2); Ey = 1j * h * u / np.sqrt(2)
    Ez = (1j / k) * (np.gradient(Ex, d, axis=0) + np.gradient(Ey, d, axis=1))
    Bx = (np.gradient(Ez, d, axis=1) - 1j * k * Ey) / (1j * k); By = (1j * k * Ex - np.gradient(Ez, d, axis=0)) / (1j * k)
    Bz = (np.gradient(Ey, d, axis=0) - np.gradient(Ex, d, axis=1)) / (1j * k)
    E = np.array([Ex, Ey, Ez]); B = np.array([Bx, By, Bz]); S = np.real(np.cross(E, np.conj(B), axis=0))
    return k * np.sum(X * S[1] - Y * S[0]) / np.sum(S[2])
R1 = {}
for kw in (10, 30, 100):
    a, b = beam(+1, kw), beam(-1, kw); R1[kw] = (a, b); P(f'  k w0 = {kw:4d}: h = +1 -> {a:+.6f}; h = -1 -> {b:+.6f}')
P('== R2: dwie przeciwbiezne fale (pedy znosza sie, energie rowne): J_z = h1 - h2 w jednostkach E/omega na fale ==')
JZ = sorted({h1 - h2 for h1 in (1, -1) for h2 in (1, -1)})
for h1 in (1, -1):
    for h2 in (1, -1): P(f'  h1 {h1:+d} (fala +z), h2 {h2:+d} (fala -z): J_z = {h1 - h2:+d}')
P(f'  zbior J_z = {JZ}; |J_z| = 1 {"nieosiagalne" if 1 not in [abs(j) for j in JZ] else "osiagalne"} (przy E = hbar omega na fale: J_z w jednostkach hbar)')
P('== R3: obrot R_y(pi) konfiguracji h1 = h2 (J_z = 0) ==')
Ry = np.diag([-1.0, 1.0, -1.0])
def mode(sgn, h, r):   # field of the wave along sgn*z with helicity h at points r (3 x N); e(-z) defined as R_y(pi) e(+z)
    e = np.array([1, 1j * h, 0]) / np.sqrt(2); e = e if sgn > 0 else Ry @ e
    return e[:, None] * np.exp(1j * sgn * r[2])[None, :]
rng = np.random.default_rng(1191); r = rng.normal(size=(3, 64)) * 3
R3 = {}
for h in (1, -1):
    modes = [mode(+1, h, r), mode(-1, h, r)]; A = np.array([m.ravel() for m in modes]).T
    M = np.zeros((2, 2), complex)
    for j, s in enumerate((+1, -1)):
        rot = Ry @ mode(s, h, Ry.T @ r); M[:, j] = np.linalg.lstsq(A, rot.ravel(), rcond=None)[0]
    ev = np.sort(np.linalg.eigvals(M).real); perm = M[0, 0] * M[1, 1] + M[0, 1] * M[1, 0]; R3[h] = (ev, perm)
    P(f'  h = {h:+d}: mapa modow [[{M[0,0].real:+.3f}, {M[0,1].real:+.3f}], [{M[1,0].real:+.3f}, {M[1,1].real:+.3f}]]; klasycznie (a1, a2 dowolne) wartosci wlasne {ev[0]:+.6f}, {ev[1]:+.6f};'
      f' kwantowo (po jednym kwancie w modzie) permanent {perm.real:+.6f}')
P('  wymagane dla |J, M = 0>: (-1)^J -- J = 0: +1, J = 1: -1, J = 2: +1')
H = {}
H['w'] = all(abs(R1[100][0] - 1) <= 1e-3 and abs(R1[100][1] + 1) <= 1e-3 for _ in [0])
H['z'] = JZ == [-2, 0, 2]
H['k'] = all(abs(R3[h][0][0] + 1) < 1e-9 and abs(R3[h][0][1] - 1) < 1e-9 for h in (1, -1))
H['q'] = all(abs(R3[h][1] - 1) < 1e-9 for h in (1, -1))
H['p'] = H['q']
for q, t in (('w', 'R1 omega J_z / E = h do 1e-3 przy k w0 = 100'), ('z', 'R2 |J_z| = 1 nieosiagalne'), ('k', 'R3 klasycznie oba znaki (J = 1, M = 0 dozwolone)'),
             ('q', 'R3 kwantowo tylko +1 (J = 1, M = 0 zabronione)'), ('p', 'J = 0 (p-Ps) dozwolone w obu opisach')):
    P(f'H1191{q} ({t}): {"TAK" if H[q] else "NIE"}')
P(f'H1191g (GLOWNA: w, z, k, q): {"TAK" if all(H[x] for x in "wzkq") else "NIE"}')
P('Wniosek wg regul: J = 1 -> 2 fale: |M| = 1 wykluczone przez moment pedu fal (klasyczne J/E = 1/omega + Planck E = hbar omega);'
  ' M = 0 wykluczone dopiero przez jeden kwant na mod (symetria Bosego) -- klasycznie dozwolone.  Kanaly: p-Ps (J = 0) 2 fale dozwolone; o-Ps (J = 1) zabronione.')
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out', 'ana1191.txt'), 'w').write('\n'.join(OUT) + '\n')
