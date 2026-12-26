# Audit 1349: checks of the English translation Artykul-prototyp-en.md against Artykul-prototyp.md (rules R1-R4 of prereg1349.txt).
# python3 -B doc1349.py -> out/doc1349.txt.  ENV (code test only): PL1349, EN1349 (paths), NOWRITE.
import os, re, collections
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(H, '..', '..', '..'); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
PL = open(os.environ.get('PL1349', os.path.join(R, 'Artykul-prototyp.md')), encoding='utf-8').read()
EN = open(os.environ.get('EN1349', os.path.join(R, 'Artykul-prototyp-en.md')), encoding='utf-8').read()
def nums(s, pl):
    s = s.replace('{,}', '.' if pl else '{,}')
    if pl: s = re.sub(r'(?<=\d),(?=\d)', '.', s)
    return collections.Counter(re.findall(r'\d+(?:\.\d+)*', s))
np_, ne = nums(PL, True), nums(EN, False)
miss = {k: v - ne[k] for k, v in np_.items() if ne[k] < v}
P(f'R1 (GLOWNA): liczby -- {sum(np_.values())} wystapien w PL ({len(np_)} roznych); brakujace w EN: {sum(miss.values())} {dict(sorted(miss.items())[:40])}')
P(f'R1 {"TAK" if not miss else "NIE"}')
P(f'   raport: liczby w EN, ktorych nie ma w PL: {dict(sorted({k: v - np_[k] for k, v in ne.items() if v > np_[k]}.items())[:40])}')
def refs(s, pl):   # 1349 przebieg 2: decimal comma -> point also here (PL caption '[... 1,500]' gave a false '500' in przebieg 1)
    if pl: s = re.sub(r'(?<=\d),(?=\d)', '.', s.replace('{,}', '.'))
    return collections.Counter(n for g in re.findall(r'\[([^\]]*\d[^\]]*)\]', s) for n in re.findall(r'(?<![\d.])\d{3,4}(?![\d.])', g))
rp, re_ = refs(PL, True), refs(EN, False); ok2 = rp == re_
P(f'R2 {"TAK" if ok2 else "NIE"} (numery w nawiasach [..]: PL {sum(rp.values())}, EN {sum(re_.values())}; roznica PL-EN {dict(rp - re_)}, EN-PL {dict(re_ - rp)})')
def tables(s): return [[c.strip() for c in l.strip().strip('|').split('|')] for l in s.splitlines() if l.lstrip().startswith('|')]
tp, te = tables(PL), tables(EN); ok3 = len(tp) == len(te) and all(len(a) == len(b) and all(x.count(';') == y.count(';') for x, y in zip(a, b)) for a, b in zip(tp, te))
P(f'R3 {"TAK" if ok3 else "NIE"} (wiersze tabel PL {len(tp)}, EN {len(te)}; ta sama liczba komorek i srednikow w kazdej komorce)')
hp = [len(m) for m in re.findall(r'^(#+) ', PL, re.M)]; he = [len(m) for m in re.findall(r'^(#+) ', EN, re.M)]
fp = re.findall(r'\]\((figures/[^)]+)\)', PL); fe = re.findall(r'\]\((figures/[^)]+)\)', EN); ok4 = hp == he and fp == fe
P(f'R4 {"TAK" if ok4 else "NIE"} (naglowki PL {hp} / EN {he}; rysunki PL {fp} / EN {fe})')
if not os.environ.get('NOWRITE'): open(os.path.join(H, 'out', 'doc1349.txt'), 'w').write('\n'.join(OUT) + '\n')
