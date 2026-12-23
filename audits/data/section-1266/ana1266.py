# Audit 1266: double counting of alpha^6 in the track-1116 Ps lines?  Classification C1-C3 (engine source of the CMY block, its
# spin-independent rational terms, spinless track runs) and three line variants A / B / C vs measurements (as 1231).
import os, re, math
D = os.path.dirname(os.path.abspath(__file__)); B0 = os.path.join(D, '..'); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def rd(p): return open(os.path.join(B0, p)).read()
EV = 4.135667696e-3; a = 1 / 137.035999177; MC = 0.51099895e6 * a ** 6 / 4.135667696e-9   # m c^2 alpha^6 in MHz
src = rd('../../modules/crem_collapse.hpp')
c1 = 'The full order (radiative, recoil, annihilation,' in src and 'radiative recoil)' in src
z3, l2, p2 = 1.2020569031595942, math.log(2), math.pi ** 2
rat = {n: (-7 / n + 17 / (12 * n * n) - 69 / (16 * n ** 3)) / (32 * n ** 3) for n in (1, 2)}
pc = src.count('b=-69.0/(512.0*x3)') + src.count('-69.0/(512.0*x3)')
c2 = all(abs(v) > 0 for v in rat.values()) and src.count('-69.0/(512.0*x3)') == 4
jobs = [rd(f'section-{s}/runs/jobs{s}.py') for s in (1244, 1245, 1248)]
j44 = os.popen(f"python3 -B {os.path.join(B0, 'section-1244', 'runs', 'jobs1244.py')}").read()
c3 = ' MS1=0 MS2=0 ' in j44 and ' SPHI=0 ' in j44
P(f'C1 (zrodlo: pelny rzad z odrzutem): {c1}; C2 (czlony bez spinu i logarytmu: S n1 {rat[1] * MC:+.3f}, n2 {rat[2] * MC:+.3f} MHz; P -69/(512 n^3) w 4 galeziach): {c2}; C3 (biegi bez spinu MS1 = MS2 = 0, SPHI 0): {c3}')
v = 'podwojne' if c1 and c2 and c3 else 'rozlaczne'
P(f'H1266k (GLOWNA): {v}')
# CMY spin-averaged per state (MHz)
def Sav(n):
    h = math.log(a / n) + sum(1 / k for k in range(1, n))
    return (-h + 141 / 4 * z3 / p2 + (137 / 6 - 68 / p2) * l2 + 1421 / (27 * p2) - 2435 / 432 - 7 / n + 17 / (12 * n * n) - 69 / (16 * n ** 3)) / (32 * n ** 3)
def Pav(x):
    b0 = -69 / (512 * x ** 3) + 119 / (240 * x ** 2) - 1 / (3 * x) - 923 / 4320 + l2 / 8 - 3 * z3 / (16 * p2) - 203 / (576 * p2)
    b1 = -69 / (512 * x ** 3) + 77 / (320 * x ** 2) - 25 / (192 * x) + l2 / 48 - z3 / (32 * p2) - 179 / (3456 * p2) + 493 / 17280
    b2 = -69 / (512 * x ** 3) + 559 / (4800 * x ** 2) - 169 / (4800 * x) + 20677 / 432000 - 3 / 80 * l2 + 9 * z3 / (160 * p2) + 13 / (128 * p2)
    bs = 163 / 4320 + 23 / (120 * x ** 2) - 69 / (512 * x ** 3) - 1 / (12 * x)
    return (b0 + 3 * b1 + 5 * b2 + 3 * bs) / 12 / x ** 3
t65 = rd('section-1265/out/ana1265.txt'); t07 = rd('section-1207/out/ana1207.txt'); t05 = rd('section-1205/out/ana1205.txt')
Dn = {st: float(re.search(rf'  {st} RCAN 1 \+ J: a ([-0-9.]+)', t65).group(1)) for st in ('1S', '2S', '2P')}
T = {'1S': float(re.search(r'1S ([-0-9.]+) MHz, 2S', t07).group(1)), '2S': float(re.search(r'2S ([-0-9.]+) MHz\n', t07).group(1))}
m = re.search(r'P k2: .*?pozne ([-0-9.]+) MHz .*?D - T ([-+0-9.]+) MHz', t05); T['2P'] = float(m.group(1)) - float(m.group(2))
CM = {'1S': Sav(1) * MC, '2S': Sav(2) * MC, '2P': Pav(2) * MC}; RA = {'1S': rat[1] * MC, '2S': rat[2] * MC, '2P': -69 / (512 * 8) / 8 * MC}
for st in ('1S', '2S', '2P'):
    d = Dn[st] - T[st]
    P(f'  {st}: odchylka toru (RCAN 1 + J) {d:+.4f} MHz = {d * EV:+.2e} ueV; CMY srednio po spinie {CM[st]:+.4f} MHz, czesc wymierna bez spinu {RA[st]:+.4f} MHz')
# line variants
t31 = rd('section-1231/out/ana1231.txt')
MEAS = {'nu0': (18501.02, 0.61, 'Gurung 2020'), 'nu1': (13012.42, 1.68, 'Hagena 1993'), 'nu2': (8627.94, 0.95, 'Sheldon 2023'), '2^3S1-2^1P1': (11180.0, 6.40, 'Ley 1994'), '1S-2S_oPs': (1233607216.4, 3.2, 'Fee 1993')}
devA, devD = float(re.search(r'A bez alpha\^6 [-0-9.]+ \(([-+0-9.]+)\)', t31).group(1)), float(re.search(r'LO [0-9.]+: bez alpha\^6 [0-9.]+ \(([-+0-9.]+)\)', t31).group(1))
g = lambda t, k, rx: float(re.search(rf'  {re.escape(k)}\s+{rx}', t).group(1).replace(',', ''))
blk = t65[t65.index('GLOWNY'):t65.index('H1265')]
Z = {}
for name in ('A', 'B', 'C'):
    zs = 0; P(f'wariant {name}' + {'A': ' (LO + alpha^5 + m alpha^6 1014, bez odchylki toru)', 'B': ' (1265: odchylka toru, bez m alpha^6)', 'C': ' (odchylka toru + m alpha^6 1014)'}[name])
    for k, (mm, sg, ref) in MEAS.items():
        v31, m6, v65 = g(t31, k, r'([0-9,.]+) MHz'), g(t31, k, r'.*?raport \+ m alpha\^6 1014 \(([-+0-9.]+)\)'), g(blk, k, r'([0-9,.]+) MHz')
        v = {'A': v31 - (devD if k == '1S-2S_oPs' else devA) + m6, 'B': v65, 'C': v65 + m6}[name]; z = (v - mm) / sg; zs += abs(z) if k != '2^3S1-2^1P1' else 0
        unit = f'{299792.458 / v:.4f} mm = {v * EV:.4f} ueV' if v < 1e6 else f'{299792458e3 / v:.6f} nm = {v * EV * 1e-6:.8f} eV'
        P(f'  {k:12s} {v:,.3f} MHz = {unit}; {ref}: {v - mm:+.3f} MHz (z {z:+.2f})')
    Z[name] = zs; P(f'  suma |z| (nu0, nu1, nu2, 1S-2S): {zs:.2f}')
P('kanaly: o-Ps (nu_J, 1S-2S), oba (singlet); odchylka toru bez spinu -- p-Ps = o-Ps z konstrukcji')
open(os.path.join(D, 'out', 'ana1266.txt'), 'w').write('\n'.join(OUT) + '\n')
