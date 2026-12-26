# Audit 1364: checks of the new "Anihilacja: co wyprowadzone, co importem" paragraph (Artykul.md) and the draft sentence (rules D1, D2 of prereg1364.txt).
import os, re
DD = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(DD, '..', '..', '..'); A = os.path.join(DD, '..'); OUT = []
def P(t): OUT.append(t); print(t)
TAB = [('1.000073', 'section-1360/out/ana1360.txt'), ('0.999906', 'section-1360/out/ana1360.txt'), ('4.117e+5', 'section-1281/out/chk1281.txt'),
       ('4.6728e+8', 'section-1281/out/chk1281.txt'), ('2,6e-6', 'section-1283/out/chk1283.txt'), ('1.000149', 'section-1174/out/ana1174.txt'),
       ('0.000213', 'section-1174/out/ana1174.txt'), ('1.000061', 'section-1174/out/ana1174.txt'), ('0.000182', 'section-1174/out/ana1174.txt'),
       ('0.859027', 'section-1363/out/ana1363.txt'), ('0.882349', 'section-1363/out/ana1363.txt'), ('125.157876', 'section-1227/out/ana1227.txt'),
       ('142.041658', 'section-1227/out/ana1227.txt'), ('1134.451', 'section-1192/out/ana1192.txt'), ('1135.049', 'section-1192/out/ana1192.txt')]
art = open(os.path.join(R, 'Artykul.md')).read(); k = art.find('**Anihilacja: co wyprowadzone, co importem.**')
par = art[k:art.find('\n\n', art.find('\n|', k) + 1) if k >= 0 else 0] if k >= 0 else ''
plain = par.replace('{,}', '.').replace(',', '.').replace('·10⁵', 'e+5').replace('·10⁸', 'e+8').replace('·10⁻⁶', 'e-6')
d1 = k >= 0
for num, src in TAB:
    s = open(os.path.join(A, src)).read(); a = num in s; b = num.replace(',', '.') in plain
    P(f'D1 {num:11s} zrodlo {src}: {"TAK" if a else "NIE"}; w akapicie: {"TAK" if b else "NIE"}'); d1 = d1 and a and b
refs = ['1050', '1174', '1175', '1184', '1192', '1227', '1281', '1283', '1360', '1363']; miss = [r for r in refs if not re.search(r'\[[^\]]*\b' + r + r'\b', par)]
dr = {}
for f in ('Artykul-prototyp.md', 'Artykul-prototyp-en.md'):
    t = open(os.path.join(R, f)).read(); dr[f] = all(re.search(r'\[[^\]]*\b' + r + r'\b[^\]]*\]', t) for r in ('1360', '1363'))
d2 = k >= 0 and not miss and all(dr.values())
P(f'D1 (GLOWNA): {"TAK" if d1 else "NIE"}'); P(f'D2: {"TAK" if d2 else "NIE"} (brak w akapicie: {miss}; szkic PL / EN: {dr})')
open(os.path.join(DD, 'out', 'chk1364.txt'), 'w').write('\n'.join(OUT) + '\n')
