# Audit 1340: rules H1340s, H1340b, H1340u (prereg1340.txt); method of ana1335 (drift rate = linear fit of J(t) from t = 5e3; J_b = zero of
# the rate, linear interpolation between neighbouring starts with sign change - -> +).  python3 -B ana1340.py -> out/ana1340.txt
# ENV (code test only): RUNS1340 = other run dir, NOWRITE.
import os, re, math, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); O = os.environ.get('RUNS1340', os.path.join(H, 'out', 'runs')); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def cols(fn):   # as ana1335
    ls = open(fn).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = {h: a[:, i] for i, h in enumerate(hd)}
    end = [l for l in ls if l.startswith('# END') or l.startswith('# STOP')]
    return c['t'], c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi), end
def rate(t, J, t0=5e3): u = t >= t0; return float(np.polyfit(t[u], J[u], 1)[0])
def jb(xs, vs):
    for i in range(len(xs) - 1):
        if vs[i] < 0 < vs[i + 1]: return xs[i] - vs[i] * (xs[i + 1] - xs[i]) / (vs[i + 1] - vs[i])
    return None
t35 = open(os.path.join(H, '..', 'section-1335', 'out', 'ana1335.txt')).read()
JB35 = dict(zip(('H_F0', 'H_F1', 'Ps_o', 'Ps_p'), [float(x) for x in re.findall(r'J_b ([0-9.]+) \(linia A', t35)]))
V35 = {(ch, int(g)): float(v) for ch_blk in re.split(r'== ', t35)[1:] for ch in [ch_blk.split()[0]]
       for g, v in re.findall(r'start (1\.[0-9]+): v ([-+0-9.e]+)', ch_blk) for g in [round(float(g) * 100)]}
oks = okb = oku = True
for ch in ('H_F0', 'H_F1', 'Ps_o', 'Ps_p'):
    P(f'== {ch} (n = 2 / 3)'); V = {}
    for g in (240, 250, 255, 260):
        t, J, end = cols(os.path.join(O, f'G{g}_{ch}.txt')); V[g] = rate(t, J)
        P(f'  start {g / 100:.2f}: v {V[g]:+.4e} /j.a.; J {J[0]:.6f} -> {J[-1]:.6f} (t {t[-1]:.0f}); {end[0] if end else "brak # END"}')
    s = V[240] < 0 and V[260] > 0 and all(cols(os.path.join(O, f'G{g}_{ch}.txt'))[2] and 'STOP' not in cols(os.path.join(O, f'G{g}_{ch}.txt'))[2][0] for g in V)
    oks &= s; b = jb([2.40, 2.50, 2.55, 2.60], [V[240], V[250], V[255], V[260]]); okb &= b is not None and abs(b - 2.5) <= .01
    P(f'  H1340s {ch}: {"TAK" if s else "NIE"} (2,40 ku 2, 2,60 ku 3)')
    P(f'  H1340b {ch}: {"TAK" if b is not None and abs(b - 2.5) <= .01 else "NIE"} (J_b {b if b is None else round(b, 4)}; prog |J_b - 2,5| <= 0,01; n = 1 / 2 w 1335: {JB35[ch]})')
    P(f'  raport: v(2,40) / v(1,40) {V[240] / V35[ch, 140]:+.3f}, v(2,60) / v(1,60) {V[260] / V35[ch, 160]:+.3f}')
P(f'H1340s: {"TAK" if oks else "NIE"}'); P(f'H1340b (GLOWNA): {"TAK" if okb else "NIE"}')
for ch in ('H_F0', 'H_F1'):
    P(f'== {ch} U0 1e-6 (n = 1 / 2)'); V = {}
    for g in (140, 150, 155, 160):
        t, J, end = cols(os.path.join(O, f'G{g}_{ch}_u10.txt')); V[g] = rate(t, J)
        P(f'  start {g / 100:.2f}: v {V[g]:+.4e} /j.a. (v / v(2e-7, 1335) {V[g] / V35[ch, g]:+.3f}); J {J[0]:.6f} -> {J[-1]:.6f}; {end[0] if end else "brak # END"}')
    b = jb([1.40, 1.50, 1.55, 1.60], [V[140], V[150], V[155], V[160]]); u = b is not None and abs(b - 1.5) <= .01 and abs(b - JB35[ch]) <= .005; oku &= u
    P(f'  H1340u {ch}: {"TAK" if u else "NIE"} (J_b {b if b is None else round(b, 4)}; 1335 przy 2e-7 {JB35[ch]}; progi |J_b - 1,5| <= 0,01, |roznica| <= 0,005)')
P(f'H1340u: {"TAK" if oku else "NIE"}')
P('kanaly: wodor F = 0 (MS1 -1/2), F = 1 (+1/2); Ps o-Ps (+1/2, +1/2), p-Ps (+1/2, -1/2) -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(H, 'out', 'ana1340.txt'), 'w').write('\n'.join(OUT) + '\n')
