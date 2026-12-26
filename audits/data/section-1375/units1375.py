# Audit 1375: unit table for the measured lines of D, T, 3He+, 4He+ and the check that every cited code line contains its token (rule S1).
# python3 -B units1375.py -> out/units1375.txt.  ENV: NOWRITE.
import os
DD = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(DD, '..', '..', '..'); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
h = 6.62607015e-34; c = 299792458.0; e = 1.602176634e-19
L = [('D', 'F = 1/2 <-> F = 3/2', 'HFS 1S', 327.3843525222, 'maser 1972, PRA 5, 821'),
     ('D', 'F = 1/2 <-> F = 3/2', 'HFS 2S', 40.924454, 'Kolachevsky 2004'),
     ('D', 'centroid (izotopowe H - D)', '1S - 2S H minus D', 670994.334606, 'Parthey 2010, PRL 104, 233001'),
     ('D', 'centroid', 'Lamb 2S1/2 - 2P1/2', 1059.36, 'van Wijngaarden, Drake 1978 (niepewnosc do sprawdzenia)'),
     ('T', 'F = 0 <-> F = 1', 'HFS 1S', 1516.701, 'Phys. Rev. 158, 14 (1967) (liczba ze zrodla wtornego)'),
     ('3He+', 'F = 0 <-> F = 1', 'HFS 1S', 8665.64986577, 'Schneider i in. 2022 (Penning, znak konwencji)'),
     ('3He+', 'F = 0 <-> F = 1', 'HFS 2S', 1083.3549807, 'Prior, Wang 1977'),
     ('4He+', 'jeden kanal (I = 0)', 'Lamb 2S1/2 - 2P1/2', 14041.13, 'PRA 43, 3325 (1991)'),
     ('4He+', 'jeden kanal (I = 0)', 'Lamb 2S1/2 - 2P1/2', 14042.52, '2000')]
P('uklad | kanal | linia | MHz | dlugosc fali | eV | micro-eV | zrodlo')
for s, ch, ln, f, src in L:
    nu = f * 1e6; lam = c / nu; E = h * nu / e
    lam_s = f'{lam * 1e2:.4f} cm' if lam > 1e-3 else f'{lam * 1e9:.4f} nm'
    P(f'{s} | {ch} | {ln} | {f:,.6f} | {lam_s} ({lam * 1e9:.6g} nm) | {E:.6e} | {E * 1e6:.4f} | {src}'.replace(',', ' '))
d21h = 8 * 1083.3549807 - 8665.64986577; d21d = 8 * 40.924454 - 327.3843525222
P(f'raport D21 = 8 nu(2S) - nu(1S) z pomiarow: 3He+ {d21h * 1e3:.3f} kHz; D {d21d * 1e3:.3f} kHz (bez struktury jadra w rzedzie wiodacym)')
cites = [('modules/particle_species.hpp', 28, 'ParticleSpecies'), ('modules/particle_species.hpp', 11, 'spin-1/2'),
         ('modules/crem_collapse.hpp', 1330, 'qedNucleusGate'), ('modules/crem_collapse.hpp', 1645, 'I = 1/2'),
         ('audits/data/section-1045/p1045.cpp', 43, 'deuteron')]
s1 = True
for f, n, tok in cites:
    line = open(os.path.join(ROOT, f)).read().split('\n')[n - 1]; ok = tok in line; s1 &= ok
    P(f'S1 {f}:{n} zawiera "{tok}": {ok}')
P(f'S1 (GLOWNA): {"TAK" if s1 else "NIE"}')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'units1375.txt'), 'w').write('\n'.join(OUT) + '\n')
