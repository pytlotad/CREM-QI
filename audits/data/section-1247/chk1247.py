# Audit 1247: R1 -- every number in the new balance cells (Model.md rows "czesc bez spinu 1S", "czesc bez spinu 2S, 2P", "skala a"; Artykul.md row
# "relatywistyka, precesja BMT") literally in a source file, rounded as written; R2 -- no state sentence ascribes the whole Ps track deviation to classical alpha^6.
import os, re
D = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(D, '..', '..', '..'); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
src = lambda s: open(os.path.join(D, '..', f'section-{s}', 'out', f'ana{s}.txt')).read()
M = open(os.path.join(R, 'Model.md'), encoding='utf-8').read().splitlines(); A = open(os.path.join(R, 'Artykul.md'), encoding='utf-8').read().splitlines()
row = lambda L, k: [l for l in L if l.startswith(k)]
c1, c2, ca = row(M, '| część bez spinu 1S'), row(M, '| część bez spinu 2S, 2P'), row(M, '| skala a biegów przesunięcia')
ar = row(A, '| relatywistyka, precesja BMT'); assert len(c1) == len(c2) == len(ca) == len(ar) == 1
cells = {'M1S': c1[0], 'M2S': c2[0], 'Ma': ca[0], 'A': ar[0]}
# (cell, text as written, source audit, source string, decimals)
CH = [('M1S', '−0,356', 1245, '-0.3561', 3), ('M1S', '−0,744', 1245, '-0.7441', 3), ('M1S', '+0,39', 1246, '+0.3880', 2), ('M1S', '+0,40', 1246, '+0.4047', 2),
      ('M1S', '+2,182', 1246, '+2.1817', 3), ('M1S', '−1,524', 1244, '-1.5238', 3), ('M1S', '1,043', 1246, '1.0431', 3),
      ('M2S', '−0,655', 1245, '-0.6554', 3), ('M2S', '−0,686', 1245, '-0.6858', 3), ('M2S', '−1,812', 1244, '-1.8116', 3), ('M2S', '+0,03', 1245, '+0.0304', 2),
      ('A', '-0{,}356', 1245, '-0.3561', 3), ('A', '-0{,}744', 1245, '-0.7441', 3), ('A', '-0{,}655', 1245, '-0.6554', 3), ('A', '-0{,}686', 1245, '-0.6858', 3),
      ('A', '+0{,}39', 1246, '+0.3880', 2)]
ok1 = True
for c, w, s, v, d in CH:
    sv = v if v in src(s) else None
    f = f'{float(sv):+.{d}f}' if sv else 'BRAK'; fw = w.replace('−', '-').replace('{,}', '.').replace(',', '.'); fw = fw if fw[0] in '+-' else '+' + fw
    good = sv is not None and sv in src(s) and abs(float(fw) - float(f)) < 1e-12 and w in cells[c]; ok1 &= good
    P(f'  {c}: "{w}" <- ana{s} {sv} -> {f}: {"OK" if good else "BLAD"}')
P(f"R1: {'TAK' if ok1 else 'NIE'} ({len(CH)} liczb)")
bad = [k for k, t in cells.items() if re.search(r'klasyczn\w* (α⁶|\$\\alpha\^6\$)', t) and not ('1S poza Darwinem' in t or 'toru 1S' in t or 'niesprawdzony' in t)]
P(f"R2: {'TAK' if not bad else 'NIE ' + str(bad)}")
open(os.path.join(D, 'out', 'chk1247.txt'), 'w').write('\n'.join(OUT) + '\n')
