# Audit 1192: measurement argument for a common contact density of p-Ps and o-Ps.  python3 -B ana1192.py (mpmath 30 digits)
# R1: Ps 1S HFS lowest order with rho_T = x rho_S: [ (1/3)(x/4 + 3/4) + (1/4) x ] alpha^4 m c^2 / h  (magnetic contact + virtual annihilation, triplet only).
# R2: tau(o-Ps) / tau(p-Ps): lowest order 1/eps_OP and with the one-loop vertex factors used by the engine (import #11).
import os, mpmath as mp
mp.mp.dps = 30; OUT = []
def P(t): OUT.append(t); print(t, flush=True)
al = 1 / mp.mpf('137.035999177'); mc2 = mp.mpf('510998.95'); h = mp.mpf('4.135667696e-15'); U = al**4 * mc2 / h / 1e9
HM = mp.mpf('203.38910'); R = mp.mpf('142.04e-9') / mp.mpf('125.14e-12')
P(f'== R1: HFS Ps 1S, rzad wiodacy, alpha^4 mc^2/h = {mp.nstr(U, 9)} GHz; pomiar 203,38910(74) GHz (Ritter i in. 1984) ==')
r1 = {}
for lab, x in (('1', mp.mpf(1)), ('1/1135,05', 1 / R), ('1135,05', R)):
    v = ((x / 4 + mp.mpf(3) / 4) / 3 + x / 4) * U; r1[lab] = v
    P(f'  rho_T / rho_S = {lab:10s}: {mp.nstr(v, 9)} GHz; wzgledem pomiaru {mp.nstr((v / HM - 1) * 100, 4)} %')
eps = 4 * (mp.pi**2 - 9) * al / (9 * mp.pi); fp = 1 - (5 - mp.pi**2 / 4) * al / mp.pi; fo = 1 - mp.mpf('10.286606') * al / mp.pi
r_lo = 1 / eps; r_1l = 1 / eps * fp / fo
P(f'== R2: tau o-Ps / tau p-Ps; pomiar 142,04 ns / 125,14 ps = {mp.nstr(R, 7)} (Vallery i in. 2003; Al-Ramadhan i Gidley 1994) ==')
P(f'  1 / eps_OP = {mp.nstr(r_lo, 7)} ({mp.nstr((r_lo / R - 1) * 100, 4)} %); z czynnikami jednej petli p {mp.nstr(fp, 7)}, o {mp.nstr(fo, 7)}: {mp.nstr(r_1l, 7)} ({mp.nstr((r_1l / R - 1) * 100, 4)} %)')
H = {'h': abs(r1['1'] / HM - 1) < .01 and abs(r1['1/1135,05'] / HM - 1) > .4 and abs(r1['1135,05'] / HM - 1) > .4, 'r': abs(r_1l / R - 1) < 1e-3}
for q, t in (('h', 'HFS: wspolna gestosc w 1 %, rozne o 1135x wykluczone (> 40 %)'), ('r', 'stosunek p/o z wierzcholka (eps_OP + jedna petla) do 0,1 %')):
    P(f'H1192{q} ({t}): {"TAK" if H[q] else "NIE"}')
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out', 'ana1192.txt'), 'w').write('\n'.join(OUT) + '\n')
