# Audit 1325: rules V, H1325j (main), H1325e, H1325o (prereg1325.txt).  Photon jump 2P -> 1S in the prototype (track 1116): does the orbit started on
# the 1S torus in the field left by 2P (J) hold the n = 1 lock like the same orbit in an empty field (R)?  Levels as in ana1217:
# E = HA (EJs - cm), cm with k = mu / n^3, sin^4-weighted window mean; J = J_tot + Lcm (dtheta - 2 pi) / 2 pi.
# ENV: RUNS (default out/runs), S (dump dir, default scratchpad s1325), NOWRITE.
import os, math, struct, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ.get('RUNS', os.path.join(D, 'out', 'runs'))
S = os.environ.get('S', '/tmp/claude-1000/s/069245006898/scratchpad/s1325'); OUT = []
HA = 6579683920.502; MHZ = 4.135667696e-3   # Hartree in MHz (CODATA 2018), ueV per MHz
def P(t): OUT.append(t); print(t, flush=True)
def cols(fn):
    ls = open(fn).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = {h: a[:, i] for i, h in enumerate(hd)}
    c['ok'] = any(l.startswith('# END') for l in ls[-3:]) and not any('STOP' in l for l in ls); return c
def av(t, y, a, b): u = (t >= a) & (t <= b); w = np.sin(np.pi * (t[u] - a) / (b - a)) ** 4; return float((w * y[u]).sum() / w.sum())
def run(fn, n, mu, W):
    c = cols(fn); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); t = c['t']; b = slice(2, 22); k = mu / n ** 3
    dE, dJ = c['EJa'] - c['EJi'], c['dJc']; cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean()); E = HA * (c['EJs'] - cm); u = (t >= W[0]) & (t <= W[1])
    bad = np.nonzero(np.abs(J - n) > 1e-4)[0]; tt = float(t[bad[-1]]) if len(bad) else 0.0
    return dict(ok=c['ok'], J=float(J[u].mean()) - n, Jmax=float(np.abs(J[u] - n).max()), E=av(t, E, *W), tlast=tt, tend=float(t[-1]))
def dump(fn):
    b = open(fn, 'rb').read(); ng, = struct.unpack_from('i', b, 0); dx, bx, ph, pr, th, td = struct.unpack_from('6d', b, 4); o = 4 + 48
    ps = np.frombuffer(b, np.complex128, ng * ng, o).reshape(ng, ng); ch = np.frombuffer(b, np.complex128, ng * ng, o + 16 * ng * ng).reshape(ng, ng)
    return ng, dx, bx, th, ps, ch
def overlap(fn, a, e):   # max |field| of the old orbit on the new orbit (pericentre along +x in the lab, field frame turned by -THX), relative to the max
    ng, dx, bx, th, ps, ch = dump(fn); q = np.linspace(0, 2 * np.pi, 4000, endpoint=False); r = a * (1 - e * e) / (1 + e * np.cos(q))
    x, y = r * np.cos(q), r * np.sin(q); c, s = math.cos(th), math.sin(th); fx, fy = c * x + s * y, -s * x + c * y
    i, j = np.rint((fx + bx) / dx).astype(int), np.rint((fy + bx) / dx).astype(int); res = []
    for f in (ps, ch):
        m = np.abs(f); v = m[i, j]; res += [float(v.max() / m.max()), float((v > 0).mean())]
    return th, res
CH = {'H_F0': (1836.15267343, 'F = 0'), 'H_F1': (1836.15267343, 'F = 1'), 'Ps_o': (1.0, 'o-Ps'), 'Ps_p': (1.0, 'p-Ps')}
P('== K1 (local1325 bez nowych przelacznikow = local1215 bajtowo)'); k1 = open(os.path.join(RUNS, 'k1.txt')).read().split('\n'); P('  ' + ' | '.join(l for l in k1 if l))
K1 = sum('identyczne' in l for l in k1) == 2
okV = okJ = okE = okO = True
for ch, (m1, lab) in CH.items():
    mu = m1 / (m1 + 1); A = run(os.path.join(RUNS, f'A_{ch}.txt'), 2, mu, (1e5, 2e5)); Jr = run(os.path.join(RUNS, f'J_{ch}.txt'), 1, mu, (1e5, 3e5))
    R = run(os.path.join(RUNS, f'R_{ch}.txt'), 1, mu, (1e5, 3e5))
    a1 = 1 / mu; e1 = 0.0 if ch.startswith('H') else 0.866025403784; th, ov = overlap(os.path.join(S, f'{ch}.bin'), a1, e1)
    v = A['ok'] and abs(A['J']) <= 1e-4 and R['ok'] and abs(R['J']) <= 1e-4; okV &= v
    j = Jr['ok'] and abs(Jr['J']) <= 1e-4; okJ &= j; dE = Jr['E'] - R['E']; okE &= abs(dE) <= 0.05
    o = (ov[0] == 0.0) if ch.startswith('H') else (ov[0] > 1e-3); okO &= o
    P(f'== {ch} ({lab})')
    P(f"  A (2P do 2e5): END bez STOP {A['ok']}, <J> - 2 {A['J']:+.3e} (okno 1e5-2e5), max |J - 2| {A['Jmax']:.3e}")
    for nm, r in (('R (puste pole)', R), ('J (pole 2P)', Jr)):
        P(f"  {nm}: END bez STOP {r['ok']}, <J> - 1 {r['J']:+.3e}, max |J - 1| {r['Jmax']:.3e} (okno 1e5-3e5); ostatnie |J - 1| > 1e-4 przy t {r['tlast']:.0f}; t konca {r['tend']:.0f}")
    P(f"  poziom 1S: R {R['E']:.4f} MHz, J {Jr['E']:.4f} MHz; J - R {dE:+.4f} MHz = {dE * MHZ:+.3e} ueV")
    P(f'  zaklad pol na nowej orbicie (THX zrzutu {th:+.4f}): psi max {ov[0]:.3e} (udzial punktow > 0: {ov[1]:.3f}), chi max {ov[2]:.3e} ({ov[3]:.3f})')
P(f"K1: {'TAK' if K1 else 'NIE'}"); P(f"V: {'TAK' if okV else 'NIE'}"); P(f"H1325j (GLOWNA): {'TAK' if okJ else 'NIE'}")
P(f"H1325e: {'TAK' if okE else 'NIE'}"); P(f"H1325o: {'TAK' if okO else 'NIE'}")
if not os.environ.get('NOWRITE'): open(os.path.join(D, 'out', 'ana1325.txt'), 'w').write('\n'.join(OUT) + '\n')
