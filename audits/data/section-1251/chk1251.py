# Audit 1251: R1 -- every audit cited in out/przeglad1251.md exists in the Model.md audit list ("- **Audyt N (") or as a paragraph ("**Audyt N --").
import os, re
D = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(D, '..', '..', '..')
m = open(os.path.join(R, 'Model.md'), encoding='utf-8').read(); t = open(os.path.join(D, 'out', 'przeglad1251.md'), encoding='utf-8').read()
body = t.split('## A.', 1)[1]
cited = set()
for cell in re.findall(r'\| ([0-9][0-9, –]*) \|\n', body): 
    for a in re.split(r',\s*', cell.strip()):
        if '–' in a: x, y = map(int, a.split('–')); cited |= set(range(x, y + 1))
        elif a: cited.add(int(a))
miss = sorted(a for a in cited if f'- **Audyt {a} (' not in m and f'**Audyt {a} —' not in m)
out = [f'audyty cytowane w kolumnie audytow: {len(cited)}', f'brak w Model.md: {miss}', f"R1: {'TAK' if not miss else 'NIE'}"]
print('\n'.join(out)); open(os.path.join(D, 'out', 'chk1251.txt'), 'w').write('\n'.join(out) + '\n')
