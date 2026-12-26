# Audit 1350: completeness of the bibliography of Artykul-prototyp.md (PL) and Artykul-prototyp-en.md (EN).  Rules B1, B2 (prereg1350.txt).
# B1: every entry (and every work in a ';'-separated entry) has journal + volume + first page / article number + year, or arXiv id + title.
# B2: every work cited in the text or the comparison table (surname + year) has an entry.  python3 -B doc1350.py -> out/doc1350.txt
import os, re
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(H, '..', '..', '..'); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
JR = r'(Phys\. Rev\.( Lett\.| A)?|Phys\. Lett\. B|PNAS|Nat\. Commun\.|Chaos|Symmetry|Front\. Phys\.|C\. R\. M\u00e9canique) \d+, \d+[\d\u2013-]* \((19|20)\d\d\)'
ok1 = ok2 = True
for fn, head in (('Artykul-prototyp.md', '## Literatura'), ('Artykul-prototyp-en.md', '## References')):
    s = open(os.path.join(R, fn), encoding='utf-8').read(); bib = s[s.index(head):]; body = s[:s.index(head)]
    ents = [l[2:] for l in bib.splitlines() if l.startswith('- ')]; bad = []
    for e in ents:
        for w in [x for x in re.split(r';\s+(?=[A-Z\u00c1][a-z\u00e1-\u017e]+ [A-Z\u00c1]\.)', e)]:
            if not (re.search(JR, w) or re.search(r'arXiv:\d{4}\.\d{4,5}', w) and re.search(r'[\u201e\u201c"].+[\u201d"]', w)): bad.append(w[:90])
    P(f'== {fn}: pozycji {len(ents)}'); [P(f'   brak danych: {b}') for b in bad]
    P(f'B1 {fn}: {"TAK" if not bad else "NIE"}'); ok1 &= not bad
    cited = set(re.findall(r'(Fort|Perrard|L\u00f3pez|Tambasco|Jamet|Dagan|Durey|Darrow|Hagley|Fee|Ritter|Ishida|Gurung|Hagena|Sheldon|Bickel)', body))
    miss = sorted(c for c in cited if c not in bib); P(f'B2 {fn}: {"TAK" if not miss else "NIE"} (cytowane w tekscie: {sorted(cited)}; bez pozycji: {miss})'); ok2 &= not miss
P(f'B1 (GLOWNA): {"TAK" if ok1 else "NIE"}'); P(f'B2: {"TAK" if ok2 else "NIE"}')
if not os.environ.get('NOWRITE'): open(os.path.join(H, 'out', 'doc1350.txt'), 'w').write('\n'.join(OUT) + '\n')
