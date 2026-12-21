# Audit 1209: Artykul.md 5.3 table vs Model.md prototype balance (no runs).  Mapping written before edits.
# H1209m: every Model balance row maps to an Artykul 5.3 row (first-cell prefix) or to text citations present in Artykul.md.
# H1209n: every number in the Artykul 5.3 rows marked NEW / UPDATED appears in the Model balance block (after normalisation).
import os, re, sys
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..'); OUT = []
def P(t): OUT.append(t); print(t)
M = open(os.path.join(R, 'Model.md'), encoding='utf-8').read().splitlines(); A = open(os.path.join(R, 'Artykul.md'), encoding='utf-8').read()
a = [i for i, l in enumerate(M) if l.startswith('**Bilans prototypu pola lokalnego')][0]; t0 = next(i for i in range(a, len(M)) if M[i].startswith('| wielkość'))
rows = []; i = t0 + 2
while M[i].startswith('|'): rows.append(M[i].split('|')[1].strip()); i += 1
blk = '\n'.join(M[a:i])
s = A.index('### 5.3.'); e = A.index('### 5.4.'); sec = A[s:e]; arows = [l.split('|')[1].strip() for l in sec.splitlines() if l.startswith('| ') and not l.startswith('| wielkość') and not l.startswith('|---')]
MAP = {  # Model row prefix -> ('row', Artykul row prefix) or ('text', [citations])
 'blokada J': ('row', 'poziomy $n$'), 'energia = Bohr': ('row', 'poziomy $n$'), 'blokada L = l': ('row', 'moment $L'),
 'relatywistyka (Sommerfeld)': ('row', 'relatywistyka, precesja BMT'), 'precesja spinu': ('row', 'relatywistyka, precesja BMT'),
 'ciemność stanu': ('text', ['876']), '2P₃/₂ − 2P₁/₂ wodoru': ('row', '$2P_{3/2}-2P_{1/2}$ wodoru'), 'Darwin stanów S': ('row', 'Darwin, nadsubtelna'),
 'nadsubtelna stanów S': ('row', 'Darwin, nadsubtelna'), '1S p-Ps / o-Ps': ('row', 'Darwin, nadsubtelna'), 'Ps n = 2': ('row', '$\\nu_J$ o-Ps'),
 'przejście 2 → 1': ('row', 'przejście $2\\to1$'), 'skalowanie tempa': ('text', ['973']), 'τ 2p wodoru': ('row', '$\\tau(2p)$ wodoru'),
 'reguła Δl': ('row', 'reguła $\\Delta l$'), 'kształt stanu': ('row', 'reguła $\\Delta l$'), 'reguła Borna': ('text', ['1054']),
 'prowadzenie fazą pola, linia 2P': ('row', 'prowadzenie fazą pola, linia 2P'), 'odrzut poziomu': ('row', 'odrzut poziomu'),
 'przestrzeń pól': ('text', ['1170']), 'prowadzenie fazą pola stanów 1S': ('row', 'prowadzenie fazą pola, linia 2P')}
NEW = ['prowadzenie fazą pola, linia 2P', 'odrzut poziomu', '1S–2S o-Ps', '$\\tau(2p)$ wodoru']
P(f'Model: {len(rows)} wierszy bilansu; Artykul 5.3: {len(arows)} wierszy')
okm = True
for r in rows:
    k = [p for p in MAP if r.startswith(p) or r.replace('*', '').startswith(p)]
    if len(k) != 1: P(f'  BRAK MAPY / NIEJEDNOZNACZNA: {r[:60]} {k}'); okm = False; continue
    kind, tgt = MAP[k[0]]
    ok = any(x.startswith(tgt) for x in arows) if kind == 'row' else all(f'{c}]' in A or f'{c},' in A for c in tgt)
    okm &= ok; P(f'  {r[:55]:55s} -> {kind} {tgt if kind == "row" else tgt}: {"jest" if ok else "BRAK"}')
P(f"H1209m: {'TAK' if okm else 'NIE'}")
norm = lambda x: x.replace('{,}', ',').replace('\\,', ' ').replace(' ', ' ').replace(' ', ' ')
nb = norm(blk); okn = True
for l in sec.splitlines():
    c = l.split('|')[1].strip() if l.startswith('| ') else ''
    if not any(c.startswith(x) for x in NEW): continue
    body = norm(l.split('|')[3]); nums = re.findall(r'\d[\d ]*,\d+|\d+(?:\.\d+)?', re.sub(r'\[[^\]]*\]', '', body))
    miss = [x.strip() for x in nums if x.strip() and x.strip() not in nb]; okn &= not miss
    P(f'  {c[:40]:40s} liczby {len(nums)}, brak w bilansie: {miss if miss else 0}')
P(f"H1209n: {'TAK' if okn else 'NIE'}")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out', sys.argv[1] if len(sys.argv) > 1 else 'comp1209.txt'), 'w').write('\n'.join(OUT) + '\n')
