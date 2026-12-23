# Audit 1265: Ps n = 2 lines and 1S-2S of track 1116 (1231 convention: run deviation from target kept) with the canonical chi clock (RCAN 1)
# and the J-reading correction of 1263 / 1264.  Runs: 1245 C2k2 (2S k2), 1248 PCk2 (2P k2), 1244 C1 (1S k4); report KAPPA -> 0.
import os, re, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
p = os.path.join(DD, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
D = DD   # exec of ana1112 overwrites D, RUNS -- reassigned here
def P(t): OUT.append(t); print(t, flush=True)
mu = 0.5; WL = (1e5, 2e5); Cv = 137; EV = 4.135667696e-3
tmp = '/tmp/claude-1000/s/069245006898/scratchpad/u1265'; os.makedirs(tmp, exist_ok=True)
SRC = {('kin', '2S', 'a'): (1204, 'ZP_k2.txt'), ('kin', '2P', 'a'): (1205, 'P_ZP_k2.txt'), ('kin', '1S', 'a'): (1207, 'S1_ZP_k4.txt'),
       ('can', '2S', 'a'): (1245, 'C2k2.txt'), ('can', '2P', 'a'): (1248, 'PCk2.txt'), ('can', '1S', 'a'): (1244, 'C1.txt'),
       ('can', '2S', 'b'): (1244, 'C2.txt'), ('can', '2P', 'b'): (1248, 'PCk4.txt'), ('can', '1S', 'b'): (1245, 'C1k8.txt')}
for sec in sorted({v[0] for v in SRC.values()}):
    nms = [v[1] for v in SRC.values() if v[0] == sec]
    with tarfile.open(os.path.join(DD, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz')) as tf: tf.extractall(os.path.join(tmp, str(sec)), members=[m for m in tf.getmembers() if os.path.basename(m.name) in nms], filter='data')
def fnd(sec, nm): return [os.path.join(a, nm) for a, _, f in os.walk(os.path.join(tmp, str(sec))) if nm in f][0]
NL = {'1S': (1, .5), '2S': (2, .5), '2P': (2, 1.5)}
def dLc(n, L): return (L / mu) * (mu / n ** 2) / (4 * Cv ** 2)
def rdD(sec, nm, st, fix):   # D as ana1245 rdn; fix: J' = J - dL (dtheta-2pi)/2pi
    n, L = NL[st]; c = cols(fnd(sec, nm)); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = slice(2, 22); k = mu / n ** 3
    if fix: J = J - dLc(n, L) * c['dtheta-2pi'] / (2 * math.pi)
    dE, dJ = c['EJa'] - c['EJi'], c['dJc']; cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean())
    return av(dict(t=c['t'], D=HA * (c['EJs'] + mu / (2 * J * J) + k * c['m1'] * c['Phi1'] / (2 * math.pi) - cm)), 'D', *WL)
REF = {'2S': -18137.9129, '2P': -3535.7844, '1S': -114987.4495}
dv = {st: rdD(*SRC['kin', st, 'a'], st, False) - REF[st] for st in REF}
P('V (czytnik na biegach 1231): ' + ', '.join(f'{st} {v:+.1e} MHz' for st, v in dv.items()) + f" -> {'TAK' if all(abs(v) <= 1e-3 for v in dv.values()) else 'NIE'}")
Dn = {(st, ab): rdD(*SRC['can', st, ab], st, True) for st in NL for ab in 'ab'}
for st in NL: P(f'  {st} RCAN 1 + J: a {Dn[st, "a"]:.4f}, b {Dn[st, "b"]:.4f} MHz; wobec biegu 1231 {Dn[st, "a"] - REF[st]:+.4f} MHz')
def lines(DS, DP, D1, tag):
    dA = (DS - DP) - (REF['2S'] - REF['2P']); d12 = (DS - D1) - (REF['2S'] - REF['1S'])
    t = open(os.path.join(DD, '..', 'section-1231', 'out', 'ana1231.txt')).read()
    MEAS = {'nu0': (18501.02, 0.61, 'Gurung 2020'), 'nu1': (13012.42, 1.68, 'Hagena 1993'), 'nu2': (8627.94, 0.95, 'Sheldon 2023'), '2^3S1-2^1P1': (11180.0, 6.40, 'Ley 1994'), '1S-2S_oPs': (1233607216.4, 3.2, 'Fee 1993')}
    P(f'{tag}: dA {dA:+.4f} MHz, d(D2 - D1) {d12:+.4f} MHz (wobec 1231)'); zs = 0
    for k, (m, sg, ref) in MEAS.items():
        old = float(re.search(rf'  {re.escape(k)}\s+([0-9,.]+) MHz', t).group(1).replace(',', '')); m6 = float(re.search(rf'  {re.escape(k)}\s+.*?raport \+ m alpha\^6 1014 \(([-+0-9.]+)\)', t).group(1))
        v = old + (d12 if k == '1S-2S_oPs' else dA); z = (v - m) / sg; zs += abs(z) if k != '2^3S1-2^1P1' else 0
        unit = f'{299792.458 / v:.4f} mm = {v * EV:.4f} ueV' if v < 1e6 else f'{299792458e3 / v:.6f} nm = {v * EV * 1e-6:.8f} eV'
        P(f'  {k:12s} {v:,.3f} MHz = {unit}; {ref}: {v - m:+.3f} MHz (z {z:+.2f}); + m alpha^6 1014 ({m6:+.3f}): {v - m + m6:+.3f} (z {(v - m + m6) / sg:+.2f})')
    return zs
z = lines(Dn['2S', 'a'], Dn['2P', 'a'], Dn['1S', 'a'], 'GLOWNY (RCAN 1 + J, punkty 1231)')
z64 = 9.03 + 1.76 + 4.35 + 4.69
P(f"H1265 (GLOWNA): suma |z| (nu0, nu1, nu2, 1S-2S) {z:.2f} wobec 1264 {z64:.2f} -> {'blizej pomiaru' if z < z64 else 'dalej od pomiaru'}")
x = {st: 2 * Dn[st, 'a'] - Dn[st, 'b'] for st in NL}
lines(x['2S'], x['2P'], x['1S'], 'RAPORT KAPPA -> 0 (RCAN 1 + J)')
P('RAPORT bez odchylek toru (1236, niezalezny od zegara): nu0 -4,40, nu1 -1,85, nu2 -3,02, singlet +3,66, 1S-2S +11,25 MHz')
P('HFS 1S i tau bez zmian (nie zaleza od A ani D2 - D1)')
P('kanaly: o-Ps (nu_J, 1S-2S), oba (singlet); czesci bez spinu -- p-Ps = o-Ps z konstrukcji')
open(os.path.join(DD, 'out', 'ana1265.txt'), 'w').write('\n'.join(OUT) + '\n')
