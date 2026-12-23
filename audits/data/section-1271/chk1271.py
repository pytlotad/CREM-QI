# Audit 1271: R1 -- every audit cited in the audit column of out/przeglad1271.md exists in the Model.md audit list ("- **Audyt N (") or as a
# paragraph ("**Audyt N --"); R3 -- Artykul.md state sentences (abstract, conclusions) no longer ascribe the 1S track residual to classical
# alpha^6 nor quote 0,3-10,8 sigma as the state; the narrative sentences [1246], [1251], [1256] carry the revocation [1263].
import os, re
D = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(D, '..', '..', '..')
m = open(os.path.join(R, 'Model.md'), encoding='utf-8').read(); t = open(os.path.join(D, 'out', 'przeglad1271.md'), encoding='utf-8').read()
A = open(os.path.join(R, 'Artykul.md'), encoding='utf-8').read().splitlines()
body = t.split('## A.', 1)[1]; cited = set()
for cell in re.findall(r'\| ([0-9][0-9, –]*) \|\n', body):
    for a in re.split(r',\s*', cell.strip()):
        if '–' in a: x, y = map(int, a.split('–')); cited |= set(range(x, y + 1))
        elif a: cited.add(int(a))
miss = sorted(a for a in cited if f'- **Audyt {a} (' not in m and f'**Audyt {a} —' not in m)
out = [f'audyty cytowane w kolumnie audytow: {len(cited)}', f'brak w Model.md: {miss}', f"R1: {'TAK' if not miss else 'NIE'}"]
one = lambda k: [l for l in A if k in l]
ab = one('w polu pośrednim, którego żadna'); wn = one('W tym samym prototypie rząd wiodący pozytonium'); assert len(ab) == len(wn) == 1
bad = []
for nm, l in (('streszczenie', ab[0]), ('wnioski', wn[0])):
    if '0,3–10,8' in l: bad.append((nm, '0,3-10,8'))
    if re.search(r'odchyłki[^.]*klasycznymi wyrazami \$\\alpha\^6\$', l): bad.append((nm, 'klasyczne alpha6'))
nar = one('[1246]'); s = [x for x in re.split(r'(?<=\])\. ', '\n'.join(nar)) if '[1246]' in x or '[1251]' in x or '[1256]' in x]
for x in s:
    if '[1263]' not in x: bad.append(('narracja', x[-60:]))
out += [f'zdania narracji [1246], [1251], [1256]: {len(s)}', f"R3: {'TAK' if not bad else 'NIE ' + str(bad)}"]
print('\n'.join(out)); open(os.path.join(D, 'out', 'chk1271.txt'), 'w').write('\n'.join(out) + '\n')
