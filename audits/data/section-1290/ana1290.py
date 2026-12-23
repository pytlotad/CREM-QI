# Audit 1290: VP of import 27 for mu+ mu- -- R1 (engine increments vs QM Uehling), R3 (updated forecast) -> out/ana1290.txt
import os, math
from scipy.integrate import quad
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
src = open(os.path.join(D, '..', 'section-1288', 'ana1288.py')).read().split('meV = 1e9')[0]
ns = {'__file__': os.path.join(D, '..', 'section-1288', 'ana1288.py')}; exec(src, ns)   # V(r), constants of 1288
V, lb, mmu = ns['V'], ns['lb'], ns['mmu']
mu, aB = ns['system'](mmu, mmu)
pts = [lb * k for k in (0.01, 0.1, 1, 10)]
R10 = lambda r: 2 * aB**-1.5 * math.exp(-r / aB)
q1 = quad(lambda r: V(r) * R10(r)**2 * r * r, 0, 60 * aB, points=pts, limit=400)[0]
q2s, q2p = ns['qm'](aB)
def rd(f):
    v = {}
    for line in open(f):
        t = line.split()
        for i in range(0, len(t) - 1, 2):
            try: v[t[i]] = float(t[i + 1])
            except ValueError: pass
    return v
old = rd(os.path.join(D, '..', 'section-1286', 'out', 'p1286_muon.txt')); new = rd(os.path.join(D, 'out', 'p1290_mumu.txt'))
meV = 4.135667696e-9 * 1e3; h = 4.135667696e-15; c = 299792458.0
rel = []
for k, q in (('F_1S', q1), ('F_2S', q2s), ('F_2P1/2', q2p)):
    d = (new[k] - old[k]) * meV; rel.append(abs(d / (q * 1e9) - 1)); P(f'  {k}: przyrost silnika {d:.6f} meV, QM {q*1e9:.6f} meV, wzgl. {rel[-1]:.2e}')
P(f'R1: max wzgl. {max(rel):.2e} (prog 1e-7) -> {"TAK" if max(rel) < 1e-7 else "NIE"}   (mu {mu:.6f} MeV, a_B {aB:.4f} fm)')
def three(f):
    lam = c / (f * 1e6); u, s = ('nm', 1e9) if lam < 1e-6 else ('um', 1e6) if lam < 1e-3 else ('mm', 1e3)
    return f'{f:.6e} MHz = {lam*s:.6f} {u} = {f*1e6*h:.6f} eV'
B = new['binding_MHz']
def lev(nn, Fk, Uk): return -B / nn**2 + new[Fk] + new[Uk]
o = lev(2, 'F_2S', 'U_2S_F1') - lev(1, 'F_1S', 'U_1S_F1'); p = lev(2, 'F_2S', 'U_2S_F0') - lev(1, 'F_1S', 'U_1S_F0')
P('R3 prognoza mu+ mu- (z VP e+ e-; bez kanalu orto -> e+ e-, bez wyzszych QED):')
P(f'  1S-2S orto (S 1) {three(o)};  para (S 0) {three(p)};  srodek {three(0.75*o + 0.25*p)}')
P(f"  2P - 2S (srodek spinu 2S, 2P bez struktury J w sondzie) {three(new['F_2P1/2'] - new['F_2S'] - 0.75*new['U_2S_F1'] - 0.25*new['U_2S_F0'])} = {(new['F_2P1/2'] - new['F_2S'] - 0.75*new['U_2S_F1'] - 0.25*new['U_2S_F0'])*meV:.4f} meV")
P(f"  HFS 1S {three(new['HFS_1S'])} (bez zmian: {new['HFS_1S'] == old['HFS_1S']}); tau para {new['tau_para_s']*1e12:.4f} ps, orto {new['tau_ortho_s']*1e9:.4f} ns (bez zmian: {new['tau_para_s'] == old['tau_para_s']})")
o0 = (-B/4 + old['F_2S'] + old['U_2S_F1']) - (-B + old['F_1S'] + old['U_1S_F1'])
P(f'  zmiana 1S-2S orto wzgledem 1286: {(o - o0)*meV:+.4f} meV')
open(os.path.join(D, 'out', 'ana1290.txt'), 'w').write('\n'.join(OUT) + '\n')
