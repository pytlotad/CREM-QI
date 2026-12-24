# Audit 1293: R1 -- every audit cited in the audit column of out/przeglad1293.md exists in the Model.md audit list ("- **Audyt N (")
# or as a paragraph ("**Audyt N --"); R3 -- Artykul.md state sentences corrected: abstract and 5.4 no longer say seven engine imports,
# conclusions no longer quote HFS 1s to 6e-6, 4.3 no longer calls alpha^6 ln alpha omitted, section 6 names the strong interaction [1292].
import os, re
D = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(D, '..', '..', '..')
m = open(os.path.join(R, 'Model.md'), encoding='utf-8').read(); t = open(os.path.join(D, 'out', 'przeglad1293.md'), encoding='utf-8').read()
A = open(os.path.join(R, 'Artykul.md'), encoding='utf-8').read().splitlines()
body = t.split('## A.', 1)[1]; cited = set()
for cell in re.findall(r'\| ([0-9][0-9, –]*) \|\n', body):
    for a in re.split(r',\s*', cell.strip()):
        if '–' in a: x, y = map(int, a.split('–')); cited |= set(range(x, y + 1))
        elif a: cited.add(int(a))
miss = sorted(a for a in cited if f'- **Audyt {a} (' not in m and f'**Audyt {a} —' not in m)
out = [f'audyty cytowane w kolumnie audytow: {len(cited)}', f'brak w Model.md: {miss}', f"R1: {'TAK' if not miss else 'NIE'}"]
one = lambda k: [l for l in A if k in l]
ab = one('Bilans importów jest zamknięty'); rz = one('Razem: silnik ma'); wn = one('odtwarza pomiary pozytonium do')
hf = one('- HFS 1s Ps:'); g10 = one('10. **Oddziaływanie silne:**')
assert len(ab) == len(rz) == len(wn) == len(hf) == 1
bad = []
if 'siedem osobnych' in ab[0]: bad.append('streszczenie: siedem')
if 'Razem: silnik ma 7 ' in rz[0]: bad.append('5.4: 7')
if '6\\cdot10^{-6}' in wn[0]: bad.append('wnioski: 6e-6')
if 'pominięty' in hf[0]: bad.append('4.3: pominiety')
if len(g10) != 1 or '[1292]' not in g10[0]: bad.append('6: brak oddzialywania silnego')
out += [f"R3: {'TAK' if not bad else 'NIE ' + str(bad)}"]
print('\n'.join(out)); open(os.path.join(D, 'out', 'chk1293.txt'), 'w').write('\n'.join(out) + '\n')
