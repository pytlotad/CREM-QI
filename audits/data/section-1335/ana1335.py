# Audit 1335: drift rates, J_b and capture in track 1116 (runs of runs/all.sh).  python3 -B ana1335.py -> out/ana1335.txt
import os, math, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, 'out', 'runs'); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
CH = ('H_F0', 'H_F1', 'Ps_o', 'Ps_p'); G = (80, 90, 140, 150, 155, 160)
LA = {'H_F0': 1.5422, 'H_F1': 1.5422, 'Ps_o': 1.5425, 'Ps_p': 1.5425}   # line A J_b (ana1273 / fig1333)

def cols(fn):   # as ana1325
    ls = open(fn).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = {h: a[:, i] for i, h in enumerate(hd)}
    end = [l for l in ls if l.startswith('# END') or l.startswith('# STOP')]
    return c['t'], c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi), end
def rate(t, J, t0=5e3, t1=None):
    u = (t >= t0) & ((t <= t1) if t1 else True); return float(np.polyfit(t[u], J[u], 1)[0])

V = {}; ok_s = True; JB = {}
for ch in CH:
    P(f'== {ch}')
    for g in G:
        t, J, end = cols(os.path.join(O, f'G{g}_{ch}.txt')); V[ch, g] = rate(t, J)
        P(f'  start {g / 100:.2f}: v {V[ch, g]:+.4e} /j.a.; J {J[0]:.6f} -> {J[-1]:.6f} (t {t[-1]:.0f}); {end[0] if end else "brak # END"}')
    t, J, end = cols(os.path.join(O, f'L95_{ch}.txt')); V[ch, 95] = rate(t, J, 5e3, 5e4); vall = rate(t, J)
    cap = np.where(np.abs(J - 1) < 0.005)[0]
    capt = f'wychwyt t {t[cap[0]]:.0f}' if len(cap) else f'brak do t {t[-1]:.0f}; J koniec {J[-1]:.6f}; ekstrapolacja (1 - 0,005 - J_kon) / v_kon'
    if not len(cap):
        u = t >= t[-1] - 5e4; vk = float(np.polyfit(t[u], J[u], 1)[0]); capt += f' = {(0.995 - J[-1]) / vk:.3e} j.a. (v_kon {vk:+.3e})'
    P(f'  start 0.95: v(5e3-5e4) {V[ch, 95]:+.4e}, v(calosc) {vall:+.4e}; {capt}')
    s = V[ch, 80] > 0 and V[ch, 90] > 0 and V[ch, 95] > 0 and V[ch, 140] < 0 and V[ch, 160] > 0; ok_s &= s
    P(f'  H1335s {ch}: {"TAK" if s else "NIE"}')
    xs = [1.40, 1.50, 1.55, 1.60]; vs = [V[ch, 140], V[ch, 150], V[ch, 155], V[ch, 160]]; jb = None
    for i in range(3):
        if vs[i] < 0 < vs[i + 1]: jb = xs[i] - vs[i] * (xs[i + 1] - xs[i]) / (vs[i + 1] - vs[i]); break
    JB[ch] = jb; P(f'  J_b {jb:.4f} (linia A {LA[ch]}; roznica {jb - LA[ch]:+.4f})' if jb else '  J_b: brak zmiany znaku - + w 1,40-1,60')
P(f'H1335s (GLOWNA): {"TAK" if ok_s else "NIE"}')
P('H1335k: ' + '; '.join(f'start {g}: F1/F0 {V["H_F1", g] / V["H_F0", g]:.4f}, p/o {V["Ps_p", g] / V["Ps_o", g]:.4f}' for g in (80, 90, 95, 140, 150, 155, 160)))
open(os.path.join(H, 'out', 'ana1335.txt'), 'w').write('\n'.join(OUT) + '\n')
