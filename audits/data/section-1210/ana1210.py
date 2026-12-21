# Audit 1210: rules H1210h, s (prereg1210.txt).  Residual r = D - T (Sommerfeld(mu) + BG at (Jr, L) = (3/2, 1/2)) of ZX and ZH at H (1204 archive)
# and H/2 (new runs); Richardson H -> 0 assuming order 2.  Reading as ana1204 (ana1112 rd, n = 2).
import os, math, tarfile, numpy as np
from mpmath import mpf, sqrt as ms
D = DD = os.path.dirname(os.path.abspath(__file__)); RUNS = RUNS0 = os.environ.get('RUNS', os.path.join(D, 'out', 'runs')); OUT = []
p = os.path.join(D, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')]); D = DD; RUNS = RUNS0
pr = lambda t: print(t, flush=True)
def P(t): OUT.append(t); pr(t)
S1204 = os.environ.get('S1204', '/tmp/claude-1000/s/069245006898/scratchpad/u1210')
if not os.path.exists(os.path.join(S1204, 'runs', 'ZX_k2.txt')):
    os.makedirs(S1204, exist_ok=True)
    with tarfile.open(os.path.join(DD, '..', 'section-1204', 'runs', 'runs1204.tar.xz')) as tf: tf.extractall(S1204, members=[m for m in tf.getmembers() if os.path.basename(m.name) in ('ZX_k2.txt', 'ZH_k2.txt')], filter='data')
MHZ = 4.135667696e-3; WL = (1e5, 2e5); fr = lambda Jr, L: (1 + al ** 2 / (Jr + ms(mpf(L) ** 2 - al ** 2)) ** 2) ** mpf(-.5); ok = {}; res = {}
for name, M1 in (('ZX', 50.0), ('ZH', 1836.15267343)):
    MT = M1 + 1; mu = M1 / MT; f = fr(mpf(3) / 2, mpf(1) / 2)
    T = float(mu * 137 ** 2 * (f - 1) + mpf(mu) / 8) * HA + float(-mpf(mu) ** 2 / (2 * MT) * (f - 1) ** 2 * 137 ** 2) * HA
    r = {}
    for lab, fn in (('H', os.path.join(S1204, 'runs', f'{name}_k2.txt')), ('H/2', os.path.join(RUNS, f'H2_{name}_k2.txt'))):
        c = cols(fn); R = rd(fn, .5, 1); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); u = (c['t'] >= WL[0]) & (c['t'] <= WL[1])
        jl = float(J[u].mean() - 2); x = av(R, 'x', *WL); r[lab] = av(R, 'D', *WL) - T
        if lab == 'H/2': ok[name] = R['ok'] and abs(jl) <= 1e-4 and abs(x) <= 1e-3
        P(f'  {name} {lab:3s}: END bez STOP {R["ok"]}, J - 2 {jl:+.3e}, x {x:+.3e}; r = D - T {r[lab]:+.4f} MHz ({r[lab] * MHZ:+.4e} ueV, {r[lab] / T:+.3e} wzgl.)')
    ex = r['H/2'] + (r['H/2'] - r['H']) / 3; res[name] = (r, ex)
    P(f'  {name}: r(H/2) / r(H) {r["H/2"] / r["H"]:+.4f} (rzad 2: 0,25); Richardson H -> 0 (rzad 2) {ex:+.4f} MHz = {299792.458 / abs(ex):.1f} mm = {ex * MHZ:+.4e} ueV')
P(f"H1210h: {'TAK' if all(ok.values()) else 'NIE'} (" + ', '.join(f'{k} {v}' for k, v in ok.items()) + ')')
rx = res['ZX'][0]; P(f"H1210s (GLOWNA): {'TAK' if abs(rx['H/2']) <= .5 * abs(rx['H']) else 'NIE'} (ZX |r(H/2)| {abs(rx['H/2']):.4f} wobec 0,5 |r(H)| {.5 * abs(rx['H']):.4f} MHz)")
P('kanaly: biegi bez spinu (wodor F = 0 = F = 1 z konstrukcji); Ps nie liczony (raport 1204: -1,48 MHz przy H)')
open(os.path.join(DD, 'out', 'ana1210.txt'), 'w').write('\n'.join(OUT) + '\n')
