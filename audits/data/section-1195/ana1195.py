# Audit 1195: the factor 0,52 of 1193 (H1193a NIE).  Archives only (1190: KF0/KF1, PF0/PF1; 1193: IF0/IF1, SF0/SF1, AF0/AF1), no runs.
# Corrected model: slip dJ/dt = -P/omega with P = F_rr . v ~ omega^2 F r (LL and the mutual 1/c^3 term on a circular orbit), so slip ~ omega F r;
# 1193 used omega F^2 (error).  Circular orbit, L = 1, mu 1/2: L^2/(mu r^3) = 1/r^2 - 3K'/r^4, omega = L/(mu r^2), F = 1/r^2 - 3K'/r^4.
# Checks: omega from cycle durations (IF vs KF, holding); guidance power Wp per time against omega |dJ/dt| (AF/SF vs PF).
import os, math, tarfile, numpy as np, mpmath as mp
H0 = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def parse(txt):
    ls = txt.splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()])
    return {h: a[:, i] for i, h in enumerate(hd)}
def arch(sec, names):
    tf = tarfile.open(os.path.join(H0, '..', sec, 'runs', f'runs{sec[-4:]}.tar.xz')); return {k: parse(tf.extractfile(f'runs/{k}.txt').read().decode()) for k in names}
A = arch('section-1190', ('KF0', 'KF1', 'PF0', 'PF1')); A.update(arch('section-1193', ('IF0', 'IF1', 'SF0', 'SF1', 'AF0', 'AF1')))
def slope(c):
    J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); u = c['t'] > 1e4; return float(np.polyfit(c['t'][u], J[u], 1)[0])
def omega(c, lo, hi): u = (c['t'] > lo) & (c['t'] < hi); dt = np.diff(c['t'][u]); return 2 * math.pi / float(np.mean(dt))
def wp_rate(c): u = c['t'] > 1e4; return float(np.sum(c['Wp'][u][1:]) / (c['t'][u][-1] - c['t'][u][0]))
G1, G2, C, MU, L = 2.0023318412, 2.00231930436, 137.0, mp.mpf(1) / 2, mp.mpf(1)
MS = {'F0': (-0.5, 0.5), 'F1': (0.5, 0.5)}
def Kp(ch, ssf): m1, m2 = MS[ch]; return ssf * (G1 * m1 / (2 * C)) * (-G2 * m2 / (2 * C))
def model(K):
    r = mp.findroot(lambda r: L**2 / (MU * r**3) - 1 / r**2 + 3 * K / r**4, L**2 / MU); r0 = L**2 / MU
    om = lambda r: L / (MU * r**2); F = lambda r, K: 1 / r**2 - 3 * K / r**4
    new = om(r) * F(r, K) * r / (om(r0) * F(r0, 0) * r0) - 1; old = om(r) * F(r, K)**2 / (om(r0) * F(r0, 0)**2) - 1
    return float(r / r0 - 1), float(om(r) / om(r0) - 1), float(new), float(old)
P('== R1: czestosc obiegu (IF wobec KF, orbita trzymana, 5e3 < t < 2e4) ==')
R = {}
for ch, nm in (('F0', 'p-Ps'), ('F1', 'o-Ps')):
    d, dom, new, old = model(Kp(ch, 1000)); m = omega(A['I' + ch], 5e3, 2e4) / omega(A['K' + ch], 5e3, 2e4) - 1; R['w' + ch] = (m, dom)
    P(f'  I{ch} ({nm}): d omega / omega zmierzone {m:+.4e}, model {dom:+.4e} (stosunek {m / dom:.3f})')
P('== R2: zmiana tempa zjazdu (SSF 1 i 1000 wobec 1190): model poprawiony omega F r wobec omega F^2 z preregu 1193 ==')
for pre, ssf in (('S', 1), ('A', 1000)):
    for ch, nm in (('F0', 'p-Ps'), ('F1', 'o-Ps')):
        d, dom, new, old = model(Kp(ch, ssf)); s1, s0 = slope(A[pre + ch]), slope(A['P' + ch]); m = s1 / s0 - 1; R[pre + ch] = (m, new, old)
        P(f'  {pre}{ch} ({nm}, SSF {ssf}): zmierzone {m:+.4e}; poprawiony {new:+.4e} (stosunek {m / new:.3f}); 1193 {old:+.4e} (stosunek {m / old:.3f})')
P('== R3: udzial pracy prowadzenia: Wp na jednostke czasu / (omega |dJ/dt|), t > 1e4 ==')
for k in ('PF0', 'PF1', 'AF0', 'AF1'):
    c = A[k]; om = omega(c, 1e4, 1e5); share = wp_rate(c) / (om * abs(slope(c))); R['p' + k] = share
    P(f'  {k}: Wp/czas {wp_rate(c):+.4e}, omega |dJ/dt| {om * abs(slope(c)):.4e}, udzial {share:+.4f}')
H = {'w': all(abs(R['w' + c][0] / R['w' + c][1] - 1) <= .1 for c in ('F0', 'F1')),
     'f': all(abs(R[k][0] / R[k][1] - 1) <= .1 for k in ('AF0', 'AF1', 'SF0', 'SF1')),
     'p': all(abs(R['pA' + c] - R['pP' + c]) <= .01 for c in ('F0', 'F1'))}
for q, t in (('w', 'czestosc IF/KF w 10 % modelu'), ('f', 'poprawiony model w 10 % dla AF0, AF1, SF0, SF1'), ('p', 'udzial prowadzenia zmienia sie o <= 0,01 (AF wobec PF)')):
    P(f'H1195{q} ({t}): {"TAK" if H[q] else "NIE"}')
P(f'H1195g (GLOWNA: f): {"TAK" if H["f"] else "NIE"}')
open(os.path.join(H0, 'out', 'ana1195.txt'), 'w').write('\n'.join(OUT) + '\n')
