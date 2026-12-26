# Audit 1363: kappa = 4 pi from dynamics? Classical radial fall of e+e- from Ps 1S binding to contact d = e^2/(mu c^2) with radiation; flux factor u/c at
# contact (sigma v = pi d^2 u, d = 2 r_e -> kappa / 4 pi = u/c).  Units d = c = mu = 1.  Variants V1-V3, rules K1-K3 (prereg1363.txt).
# python3 -B ana1363.py -> out/ana1363.txt
import os, math, numpy as np
from scipy.integrate import solve_ivp
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
AL = 7.2973525693e-3; r0 = 1 / AL ** 2; E0 = -AL ** 2 / 2; TOL = dict(rtol=1e-11, atol=1e-14)
MEAS = {'p-Ps': (1.000149, 0.000213, 'Al-Ramadhan, Gidley 1994'), 'o-Ps': (1.000061, 0.000182, 'Vallery i in. 2003')}
hit = lambda term: lambda r, y: y[0] - 1.0
def stop(): e = hit(0); e.terminal = True; return e
# V1: conservative non-relativistic fall, Larmor loss W along it; state (r, rdot, W); integrate in t
def f1(t, y, react):
    r, v, W = y; a = -1 / r ** 2 + ((4 / 3) * v / r ** 3 if react else 0.0); return [v, a, (2 / 3) * a * a]
res = {}
for name, react in (('V1', False), ('V2', True)):
    v0 = -math.sqrt(2 * (E0 + 1 / r0)); s = solve_ivp(lambda t, y: f1(t, y, react), (0, 1e12), [r0, v0, 0.0], events=stop(), method='DOP853', **TOL)
    r, v, W = s.y_events[0][0]
    if name == 'V1':
        u = math.sqrt(max(0.0, 2 * (E0 + 1 - W))); fan = 4 / (15 * math.sqrt(2)); Wan = fan * (1 - (1 / r0) ** 2.5)   # analytic for E0 -> 0 with finite r0
        res[name] = u; P(f'V1 (Larmor, bez reakcji): W(d) = {W:.9f} mu c^2 (analitycznie przy E0 = 0: {Wan:.9f}); predkosc toru {abs(v):.9f} c; u = sqrt(2(1 - W + E0)) = {u:.6f} c')
        k2a = abs(W - Wan) <= 1e-6
    else:
        a = -1 / r ** 2 + (4 / 3) * v / r ** 3; S = (2 / 3) * a * v; Ek = 0.5 * v * v
        res[name] = abs(v); P(f'V2 (Landau-Lifszyc): u = {abs(v):.6f} c; energia kinetyczna {Ek:.6f}, wypromieniowane (Larmor po torze) {W:.6f}, czlon Schotta przy kontakcie {S:+.6f} mu c^2')
        k3 = abs(S) > 1e-3
# V3: relativistic CM frame, two equal masses m = 2 (mu = 1), speed v each, separation r; energy 2 gamma m - 1/r = 2 m + E0 - W
def run3(rad):
    m = 2.0
    def rhs(t, y):
        r, v, W = y; g = 1 / math.sqrt(1 - v * v)
        # m d(gamma v)/dt = force on each = 1/r^2 (attraction) minus radiation drag; m gamma^3 dv/dt = 1/r^2 - Fd, with power P = Fd * (2 v) shared
        a0 = 1 / (m * g ** 3 * r * r)
        if rad:   # coherent Lienard: P = (2/3) g^6 (2a)^2; drag from energy balance P = Fd * 2v -> solve a = a0 - Fd/(m g^3), Fd = (8/3) g^6 a^2 / (2 v)
            k = (4 / 3) * g ** 3 / (v * m); a = (-1 + math.sqrt(1 + 4 * k * a0)) / (2 * k)   # root of k a^2 + a - a0 = 0
            Pw = (8 / 3) * g ** 6 * a * a
        else: a = a0; Pw = 0.0
        return [-2 * v, a, Pw]
    g0 = (2 * m + E0 + 1 / r0) / (2 * m); v0 = math.sqrt(1 - 1 / g0 ** 2)
    s = solve_ivp(rhs, (0, 1e12), [r0, v0, 0.0], events=stop(), method='DOP853', **TOL); r, v, W = s.y_events[0][0]
    return 2 * v / (1 + v * v), v, W
u30, v30, _ = run3(False); u3, v3, W3 = run3(True); res['V3'] = u3
P(f'V3 kontrola bez promieniowania: v kazdej {v30:.6f} c (gamma {1/math.sqrt(1-v30*v30):.6f}), u wzgledna {u30:.6f} c (1174: 0,8824)')
P(f'V3 (Lienard koherentny): v kazdej {v3:.6f} c, wypromieniowane {W3:.6f} mu c^2, u wzgledna {u3:.6f} c')
k2b = abs(u30 - 0.8824) <= 1e-4
inwin = lambda u: any(abs(u - m) <= 3 * s for m, s, _ in MEAS.values())
k1 = any(inwin(u) for u in res.values())
P('RAPORT: kappa = 4 pi u/c wobec pomiaru kappa / 4 pi')
for k, u in res.items():
    P(f'  {k}: u/c {u:.6f}, kappa {4*math.pi*u:.6f} (4 pi = {4*math.pi:.6f}); ' + '; '.join(f'{ch}: (u/c - {m})/{s} = {(u-m)/s:+.0f} sigma ({ref})' for ch, (m, s, ref) in MEAS.items()))
P(f'K1 (GLOWNA): {"TAK" if k1 else "NIE"} (u/c w oknie 3 sigma pomiaru p-Ps lub o-Ps w ktoryms wariancie)')
P(f'K2: {"TAK" if (k2a and k2b) else "NIE"} (V1 = 4/(15 sqrt 2) do 1e-6: {k2a}; V3 bez promieniowania = 0,8824 do 1e-4: {k2b})')
P(f'K3: {"TAK" if k3 else "NIE"} (|czlon Schotta| przy kontakcie > 1e-3 mu c^2 w V2)')
P('kanaly: p-Ps i o-Ps -- ten sam spadek (spin nie wchodzi), kazdy wobec swojego pomiaru; wodor bez anihilacji')
open(os.path.join(DD, 'out', 'ana1363.txt'), 'w').write('\n'.join(OUT) + '\n')
