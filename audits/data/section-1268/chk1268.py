# Audit 1268: R1 -- every new number in the changed state cells literally in a source file (out/anaNNNN.txt) at the written rounding,
# or a difference of two such numbers (2^3P intervals); R2 -- no state cell ascribes the 1S track residual to classical alpha^6 beyond
# Darwin, nor gives the 1231/1236 track + QED lines as the current state.
import os, re
D = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(D, '..', '..', '..'); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
src = lambda s: open(os.path.join(D, '..', f'section-{s}', 'out', f'ana{s}.txt')).read()
M = open(os.path.join(R, 'Model.md'), encoding='utf-8').read().splitlines()
A = open(os.path.join(R, 'Artykul.md'), encoding='utf-8').read().splitlines()
def one(L, k):
    r = [l for l in L if l.startswith(k)]; assert len(r) == 1, (k, len(r)); return r[0]
cells = {'M1Ps': one(M, '| 1S p-Ps / o-Ps; 1S–2S o-Ps'), 'M1S': one(M, '| część bez spinu 1S'), 'M2S': one(M, '| część bez spinu 2S, 2P'),
         'Ma': one(M, '| skala a biegów przesunięcia'), 'Mso': one(M, '| spin–orbita a (2³P)'), 'Mt': one(M, '| tensor t (2³P)'),
         'Merr': one(M, 'Błędy usunięte po drodze'),
         'Aint': one(A, 'a dla temp E1 wodoru od dokładnego QM.'), 'A12': one(A, '| 1S–2S | reszta'), 'APP': one(A, '| $2^3P_1-2^3P_0$'),
         'AnuJ': one(A, '| $\\nu_J=E(2^3S_1)-E(2^3P_J)$'), 'Asg': one(A, '| $2^3S_1-2^1P_1$ (p-Ps)'),
         'Arel': one(A, '| relatywistyka, precesja BMT'), 'A52': one(A, '| $\\nu_J$ o-Ps $n=2$'), 'A53': one(A, '| 1S–2S o-Ps |')}
def norm(w):
    w = w.replace('−', '-').replace('{,}', '.').replace(' ', '').replace(' ', '').replace(',', '.')
    m = re.fullmatch(r'([+-]?[0-9.]+)(?:·10⁻([⁰¹²³⁴⁵⁶⁷⁸⁹]+))?', w); assert m, w
    v = float(m.group(1))
    if m.group(2): v *= 10.0 ** -int(m.group(2).translate(str.maketrans('⁰¹²³⁴⁵⁶⁷⁸⁹', '0123456789')))
    return v, (len(m.group(1).split('.')[1]) if '.' in m.group(1) else 0), m.group(2)
# (cell, written, source audit, source string)
CH = [('M1Ps', '1 233 607 221,062', 1266, '1,233,607,221.062'), ('M1Ps', '243,020998', 1266, '243.020998'), ('M1Ps', '5,10178953', 1266, '5.10178953'),
      ('M1Ps', '+4,662', 1266, '+4.662'), ('M1Ps', '+1,5', 1266, '+1.46'), ('M1Ps', '+15,020', 1264, '+15.020'),
      ('M1S', '−0,7401', 1263, '-0.7401'), ('M1S', '+0,004', 1263, '+0.0040'), ('M1S', '+4,684', 1266, '+4.6837'), ('M1S', '+0,39', 1263, '+0.3851'),
      ('M2S', '−0,645', 1263, '-0.6449'), ('M2S', '+0,041', 1263, '+0.0409'), ('M2S', '+0,340', 1266, '+0.3403'), ('M2S', '+0,011', 1266, '+0.0112'),
      ('Mso', '5,40·10⁻⁵', 1267, '+5.396e-05'), ('Mso', '0,06', 1267, '+0.056'),
      ('Mt', '2,64·10⁻⁴', 1267, '+2.643e-04'), ('Mt', '4,21·10⁻⁵', 1267, '+4.207e-05'),
      ('Merr', '+0,39', 1263, '+0.3851'),
      ('A12', '+4{,}662', 1266, '+4.662'), ('A12', '+1{,}5', 1266, '+1.46'), ('A12', '+15{,}020', 1264, '+15.020'),
      ('AnuJ', '18 498,422', 1267, '18,498.422'), ('AnuJ', '13 012,628', 1267, '13,012.628'), ('AnuJ', '8 626,925', 1267, '8,626.925'),
      ('AnuJ', '−2{,}60', 1267, '-2.598'), ('AnuJ', '+0{,}21', 1267, '+0.208'), ('AnuJ', '−1{,}02', 1267, '-1.015'), ('AnuJ', '0{,}06', 1267, '+0.056'),
      ('Asg', '11 185,585', 1266, '11,185.585'), ('Asg', '+5{,}585', 1266, '+5.585'), ('Asg', '+0{,}87', 1266, '+0.87'),
      ('Arel', '−0{,}740', 1263, '-0.7401'), ('Arel', '−0{,}645', 1263, '-0.6449'), ('Arel', '+0{,}004', 1263, '+0.0040'), ('Arel', '+0{,}041', 1263, '+0.0409'),
      ('A52', '−2{,}60', 1267, '-2.598'), ('A52', '+0{,}21', 1267, '+0.208'), ('A52', '−1{,}02', 1267, '-1.015'), ('A52', '+5{,}585', 1266, '+5.585'),
      ('A52', '0{,}06', 1267, '+0.056'),
      ('A53', '+4{,}662', 1266, '+4.662'), ('A53', '+1{,}5', 1266, '+1.46')]
ok1 = True
for c, w, s, v in CH:
    have = v in src(s); vw, d, ex = norm(w); vs = float(v.replace(',', ''))
    sc = 10.0 ** -int(ex.translate(str.maketrans('⁰¹²³⁴⁵⁶⁷⁸⁹', '0123456789'))) if ex else 1.0
    good_r = abs(vs - vw) <= 0.5 * 10 ** -d * sc * (1 + 1e-9)
    good = have and good_r and w in cells[c]; ok1 &= good
    P(f'  {c}: "{w}" <- ana{s} {v if have else "BRAK"}: {"OK" if good else "BLAD"} (zrodlo {have}, zaokraglenie {good_r}, w komorce {w in cells[c]})')
# 2^3P intervals = differences of nu_J from ana1267 (arithmetic on source numbers)
s67 = src(1267); nu = [float(x.replace(',', '')) for x in re.findall(r'raport A bez skali: nu\d ([0-9,]+\.[0-9]+) MHz', s67)]
assert len(nu) == 3
i10, i21 = (nu[0] - nu[1]) / 1e3, (nu[1] - nu[2]) / 1e3; w10, w21 = f'{i10:.4f}'.replace('.', ','), f'{i21:.4f}'.replace('.', ',')
gp = f'{w10} / {w21} GHz' in cells['APP']; ok1 &= gp
P(f'  APP: 2^3P_1-2^3P_0 {i10:.6f}, 2^3P_2-2^3P_1 {i21:.6f} GHz -> "{w10} / {w21} GHz" w komorce: {"OK" if gp else "BLAD"}')
P(f"R1: {'TAK' if ok1 else 'NIE'} ({len(CH) + 1} sprawdzen)")
stale = ['+17,285', '+17{,}285', '+17{,}29', '+11,25', '+11{,}25', '−5{,}56', '18 495,46', '11 182,50', '5,4861 / 4,3856']
cur = ['1266', '1267']
bad = []
for k, t in cells.items():
    if k == 'Merr': continue
    if 'poza Darwinem' in t and not re.search(r'odwoł|błęd', t): bad.append((k, 'poza Darwinem'))
    for s in stale:
        if s in t and not any(c in t for c in cur): bad.append((k, s))
    if k in ('M1S', 'M2S', 'Ma', 'M1Ps', 'A52') and re.search(r'= klasyczny α⁶|klasyczny \$\\alpha\^6\$ \[1230', t): bad.append((k, 'klasa alpha6'))
P(f"R2: {'TAK' if not bad else 'NIE ' + str(bad)}")
open(os.path.join(D, 'out', 'chk1268.txt'), 'w').write('\n'.join(OUT) + '\n')
