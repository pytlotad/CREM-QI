# Audit 1264: J-reading correction of 1263 (precession term with L_can instead of L_kin) applied to the spinless parts of the 1231 lines
# (A = D(2S) - D(2P): 1204 ZP_k2, 1205 P_ZP_k2; 1S-2S: 1207 S1_ZP_k4).  dL = <v_t>/(4 C^2) closed form; dD = HA mu/2 (1/J'^2 - 1/J^2).
import os, re, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
p = os.path.join(DD, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
D = DD   # exec of ana1112 overwrites D, RUNS -- reassigned here
def P(t): OUT.append(t); print(t, flush=True)
mu = 0.5; WL = (1e5, 2e5); Cv = 137; EV = 4.135667696e-3
tmp = '/tmp/claude-1000/s/069245006898/scratchpad/u1264'; os.makedirs(tmp, exist_ok=True)
SRC = {'2S_k2': (1204, 'ZP_k2.txt', 2, .5), '2S_k4': (1204, 'ZP_k4.txt', 2, .5), '2P_k2': (1205, 'P_ZP_k2.txt', 2, 1.5), '2P_k4': (1205, 'P_ZP_k4.txt', 2, 1.5),
       '1S_k4': (1207, 'S1_ZP_k4.txt', 1, .5), '1S_k8': (1207, 'S1_ZP_k8.txt', 1, .5)}
for sec in (1204, 1205, 1207):
    nms = [v[1] for v in SRC.values() if v[0] == sec]
    with tarfile.open(os.path.join(DD, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz')) as tf: tf.extractall(os.path.join(tmp, str(sec)), members=[m for m in tf.getmembers() if os.path.basename(m.name) in nms], filter='data')
def fnd(sec, nm): return [os.path.join(a, nm) for a, _, f in os.walk(os.path.join(tmp, str(sec))) if nm in f][0]
def dLc(n, L): return (L / mu) * (mu / n ** 2) / (4 * Cv ** 2)   # <v_t>/(4 C^2), <1/r> = 1/a, a = n^2/mu
v1, v2 = dLc(1, .5) / 6.660362e-6 - 1, dLc(2, .5) / 1.665057e-6 - 1
P(f'dL postac zamknieta: 1S {dLc(1, .5):.6e}, 2S {dLc(2, .5):.6e}, 2P {dLc(2, 1.5):.6e}; wobec Pair 1262: {v1:+.2e}, {v2:+.2e}')
P(f"V: {'TAK' if abs(v1) <= 1e-3 and abs(v2) <= 1e-3 else 'NIE'}")
dD = {}
for k, (sec, nm, n, L) in SRC.items():
    c = cols(fnd(sec, nm)); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); dj = -dLc(n, L) * c['dtheta-2pi'] / (2 * math.pi)
    R = dict(t=c['t'], d=HA * mu / 2 * (1 / (J + dj) ** 2 - 1 / J ** 2), dj=dj, th=c['dtheta-2pi']); dD[k] = av(R, 'd', *WL)
    P(f'  {k} ({sec} {nm}): dtheta-2pi {av(R, "th", *WL):.4e}, dJ {av(R, "dj", *WL):+.4e}, dD {dD[k]:+.4f} MHz ({dD[k] * EV:+.2e} ueV)')
dA = dD['2S_k2'] - dD['2P_k2']; d12 = dD['2S_k2'] - dD['1S_k4']
P(f'dA = dD(2S k2) - dD(2P k2) {dA:+.4f} MHz (k4: {dD["2S_k4"] - dD["2P_k4"]:+.4f}); d(D2 - D1) = dD(2S k2) - dD(1S k4) {d12:+.4f} MHz (1S k8: {dD["2S_k2"] - dD["1S_k8"]:+.4f})')
t = open(os.path.join(DD, '..', 'section-1231', 'out', 'ana1231.txt')).read()
MEAS = {'nu0': (18501.02, 0.61, 'Gurung 2020'), 'nu1': (13012.42, 1.68, 'Hagena 1993'), 'nu2': (8627.94, 0.95, 'Sheldon 2023'), '2^3S1-2^1P1': (11180.0, 6.40, 'Ley 1994'), '1S-2S_oPs': (1233607216.4, 3.2, 'Fee 1993')}
for k, (m, sg, ref) in MEAS.items():
    old = float(re.search(rf'  {re.escape(k)}\s+([0-9,.]+) MHz', t).group(1).replace(',', '')); v = old + (d12 if k == '1S-2S_oPs' else dA)
    unit = f'{299792.458 / v:.4f} mm = {v * EV:.4f} ueV' if v < 1e6 else f'{299792458e3 / v:.6f} nm = {v * EV * 1e-6:.8f} eV'
    P(f'  {k:12s} {v:,.3f} MHz = {unit}; {ref}: {v - m:+.3f} MHz (z {(v - m) / sg:+.2f}); w 1231 {old - m:+.3f} (z {(old - m) / sg:+.2f})')
P(f"H1264 (GLOWNA): |dA| {abs(dA):.4f} MHz -> {'linie n = 2 bez zmian' if abs(dA) <= .2 else 'zmiana'}")
P('HFS 1S i tau bez zmian (nie zaleza od A ani D2 - D1)')
P('kanaly: o-Ps (nu_J, 1S-2S), oba (singlet); biegi czesci bez spinu -- p-Ps = o-Ps z konstrukcji')
open(os.path.join(DD, 'out', 'ana1264.txt'), 'w').write('\n'.join(OUT) + '\n')
