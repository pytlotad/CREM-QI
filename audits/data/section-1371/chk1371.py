# Audit 1371: scope of the model for the polarization correlation of the two p-Ps photons (Wu-Shaknov 1950).  Rules Z1-Z3 (prereg1371.txt).
# python3 -B chk1371.py -> out/chk1371.txt.  ENV: NOWRITE.
import os, re, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(DD, '..', '..', '..'); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
src = open(os.path.join(ROOT, 'modules', 'contact_annihilation.hpp')).read()
st = re.search(r'struct ContactAnnihilationPhotons \{(.*?)\n\};', src, re.S).group(1)
i0 = src.index('inline ContactAnnihilationPhotons drawContactAnnihilationPhotons('); fn = src[i0:src.index('\n}\n', i0)]
fields = re.findall(r'^\s*(?:int|double|Vec3)\s+([A-Za-z_]+)', st, re.M)
z1 = not re.search(r'polari|Polari|epsilon|helicity', st) and not re.search(r'polari|Polari|helicity', fn.split('polarization->')[0] if False else fn.replace('const ContactTripletPolarization* polarization', '').replace('polarization&&polarization->valid', '').replace('polarization->xi', ''))
P(f'Z1 dane: pola struct ContactAnnihilationPhotons: {fields}; dlugosc drawContactAnnihilationPhotons {fn.count(chr(10))} linii')
two = fn[fn.index('twoPhoton'):]; two = two[:two.index('return') + 40] if 'return' in two else two[:800]
P('  galaz 2 gamma (fragment): ' + ' '.join(two.split())[:400])
P('  uwaga: w funkcji jedyna "polarization" to tryplet 3 gamma (588), wykluczona z testu Z1')
# Klein-Nishina operators
def ab(th):
    e = 1 / (2 - np.cos(th)); return e + 1 / e, 2 * np.sin(th)**2
sz = np.array([[1, 0], [0, -1]]); sx = np.array([[0, 1], [1, 0]]); I = np.eye(2)
def M(th, ph):
    a, b = ab(th); return (a - b / 2) * I - (b / 2) * (np.cos(2 * ph) * sz + np.sin(2 * ph) * sx)
psi = (np.kron([1, 0], [0, 1]) - np.kron([0, 1], [1, 0])) / np.sqrt(2); rho = np.outer(psi, psi)
def N_qm(t1, t2, D): return float(np.trace(np.kron(M(t1, 0), M(t2, D)) @ rho))
def N_furry(t1, t2, D, n=720):
    s = 0
    for chi in np.arange(n) * np.pi / n:
        e1 = np.array([np.cos(chi), np.sin(chi)]); e2 = np.array([-np.sin(chi), np.cos(chi)])
        s += (e1 @ M(t1, 0) @ e1) * (e2 @ M(t2, D) @ e2)
    return s / n
def R_sep(t1, t2):   # bound: Delta term halved relative to the entangled state; constant part = a1' a2' with a' = a - b/2
    a1, b1 = ab(t1); a2, b2 = ab(t2); c = (a1 - b1 / 2) * (a2 - b2 / 2); m = b1 * b2 / 8
    return (c + m) / (c - m)
d = np.radians(82); rq = N_qm(d, d, np.pi / 2) / N_qm(d, d, 0); rf = N_furry(d, d, np.pi / 2) / N_furry(d, d, 0); rs = R_sep(d, d)
P(f'Z2 dane: theta 82 st.: R_QM {rq:.6f}; R_Furry {rf:.9f}; R_sep (granica) {rs:.9f}; roznica {abs(rf - rs):.2e}')
g = np.radians(np.arange(30, 150.001, .5)); T1, T2 = np.meshgrid(g, g); Rg = R_sep(T1, T2); k = np.unravel_index(np.argmax(Rg), Rg.shape)
a1, b1 = ab(T1); a2, b2 = ab(T2); c = (a1 - b1 / 2) * (a2 - b2 / 2); Rq = (c + b1 * b2 / 4) / (c - b1 * b2 / 4)
kq = np.unravel_index(np.argmax(Rq), Rq.shape)
P(f'Z3 dane: max R_sep {Rg[k]:.5f} przy theta {np.degrees(T1[k]):.1f} / {np.degrees(T2[k]):.1f} st.; max R_QM {Rq[kq]:.5f} przy {np.degrees(T1[kq]):.1f} st.; '
  f'pomiar 2,04(8): odstep od max R_sep {(2.04 - Rg[k]) / .08:.2f} sigma')
P(f'Z1 (GLOWNA): {"TAK" if z1 else "NIE"} (stan koncowy 2 gamma bez polaryzacji)')
P(f'Z2 (kontrola): {"TAK" if 2.80 <= rq <= 2.90 and abs(rf - rs) <= 1e-9 else "NIE"} (R_QM(82) w [2,80; 2,90]; Furry = granica do 1e-9)')
P(f'Z3: {"TAK" if Rg[k] < 1.72 else "NIE"} (max R_sep < 1,72)')
P('kanaly: p-Ps (2 gamma); o-Ps (3 gamma) poza zakresem tego audytu -- plaszczyzna 3 gamma ma polaryzacje spinow (588), nie fotonow')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'chk1371.txt'), 'w').write('\n'.join(OUT) + '\n')
