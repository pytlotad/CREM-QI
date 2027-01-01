# Audit 1423 (offline): table of prototype channel switches -- pair rule or hand setting.  Verdicts S1-S3 as in prereg1423.txt.
# The classification (TAB) is the author-of-audit judgment written as data BEFORE running; the script (i) extracts the H / Ps
# differences from jobs1325.py / jobs1335.py, (ii) checks that every cited audit line in Model.md names the switch, (iii) scans
# the switch usage lines of local1325.cpp for species constants, (iv) counts categories and prints verdicts.
import re, subprocess
D = '/home/teddy/Projekty/CREM-QI/'; A = D + 'audits/data/'
def kv(s): return dict(x.split('=', 1) for x in s.split() if '=' in x)
def jobs(n, stage=None):
    args = ['python3', '-B', A + 'section-%d/runs/jobs%d.py' % (n, n)] + ([stage, '/S'] if stage else [])
    out = subprocess.run(args, capture_output=True, text=True, check=True).stdout.splitlines()
    return {l.split()[0]: kv(l) for l in out if l.strip()}
J = {}
J.update({'1325A ' + k: v for k, v in jobs(1325, 'A').items()}); J.update({'1325B ' + k: v for k, v in jobs(1325, 'B').items()})
J.update({'1335 ' + k: v for k, v in jobs(1335).items()})
SKIP = {'MS1', 'MS2', 'DUMPF', 'LOADF', 'TEND', 'N0', 'BOXF'}   # channel spin, I/O, length, n: not pair switches
keys = set()
for name, d in J.items():
    if '_H_' not in name: continue
    tw = name.replace('_H_F0', '_Ps_o').replace('_H_F1', '_Ps_p')
    if tw not in J: continue
    p = J[tw]
    for k in set(d) | set(p):
        if k in SKIP: continue
        if d.get(k, '(dom.)') != p.get(k, '(dom.)'): keys.add(k)
print('== klucze rozne H / Ps w jobs1325 (A, B) i jobs1335:', ' '.join(sorted(keys)))
def vals(k, sp):
    s = sorted({(n.split()[0], d.get(k, '(dom.)')) for n, d in J.items() if ('_%s_' % sp) in n})
    return '; '.join('%s %s' % x for x in s)
# ---- classification (written before the run) ----
TAB = [
 ('SPHI', 'faza spinora spinu rozety w zegarze chi, bez ciaglego czlonu elektronu w psi', 1065,
  'jeden lekki spin na rozecie -> 1, dwa rownorzedne -> 0', [1355, 1356], 'nie (kod nie sprawdza mas)', 'R', 'R'),
 ('AEPSI', 'anomalna czesc BMT elektronu w zegarze psi', 1095,
  'wymaga SPHI 1; Ps ma anomalie w ciaglym BMT przez G', [1136], 'czesciowo: AEPSI != 0 wymaga SPHI 1 (:210); wartosc 2 recznie', 'R', 'W'),
 ('SOQ', 'czynnik 9/8 spin-orbity w stanach nie-S', 957,
  '9/8 warunkowo z orbit L = |kappa| (wodor ma je w orbicie); Ps recznie', [964, 1214], 'czesciowo: SPHI wyklucza SOQ (:227)', 'W', 'R'),
 ('SSD', 'pole dipola partnera w BMT, stany nie-S', 1214,
  'ciagly BMT + SSD dla dwoch rownorzednych spinow', [1355, 1356], 'czesciowo: SSD wymaga SPHI 0 (:217) -- wodor bez dipola protonu', 'C', 'R'),
 ('DARW', 'faza kontaktu pi/C^2 na perycentrum (Darwin)', 946,
  'wodor: Darwin niesie orbita L = |kappa| (1128); Ps na Langerze: kontakt jawnie', [1065, 946], 'czesciowo: SPHI wyklucza DARW (:227)', 'W', 'R'),
 ('DSEL', 'kontakt tylko dla |Lc| < LTH (stan S)', 947,
  'regula stanu (l = 0), nie pary; pochodna DARW', [947], 'nie (DSEL bez DARW nic nie robi; DARW bez DSEL dozwolone)', 'W', 'R'),
 ('HFC', 'kontakt Fermiego (2/3) g1 g2 mu^2/(m1 m2 C^2) <S1.S2> na perycentrum S', 955,
  'wielkosc z wlasnosci pary; wodor mial 1420,637 MHz w 955, w torze 1116 wylaczony przez SPHI -> DARW 0', [955], 'nie (tylko w galezi DARW :657)', 'C', 'R'),
 ('ANN', 'faza wirtualnej anihilacji 2 mu^2/(m1 m2 C^2), tylko tryplet', 962,
  'tylko czastka-antyczastka (predykat jedynie w komentarzu :8)', [962, 1215], 'nie (PT tylko z MS1 MS2; brak predykatu)', 'R', 'R'),
 ('SPS', 'bez fazy Thomasa-BMT w stanie S', 955,
  'regula stanu (zasada II); przy SPHI 1 galaz SPS pomijana bez ostrzezenia -> czlon protonu MS1 Omega1 w 1S wodoru (1127: +-66,5 MHz)', [1019, 1353], 'nie (SPHI ma pierwszenstwo :378-380, bez komunikatu)', 'C', 'R'),
 ('M1', 'masa czastki 1', 0, 'wlasnosc pary (wejscie mierzone)', [], 'tak (wejscie)', 'W', 'W'),
 ('G1', 'czynnik g czastki 1', 0, 'wlasnosc pary (wejscie mierzone)', [], 'tak (wejscie)', 'W', 'W'),
 ('E0', 'mimosrod startu (orbita 1S / 2P)', 0, 'regula spojnosci chi z przypisaniem spinu', [1357, 1358, 1422], 'nie (start recznie)', 'R', 'R'),
 ('GAM', 'A(2P)/2 pary', 0, 'GAM/mu = 7,5631e-9 w obu parach (wzor pary)', [1420, 1421], 'nie (liczba wpisana)', 'R', 'R'),
 ('KAPPA', 'prowadzenie U0 = -KAPPA dla psi', 0, 'okno niezaleznosci od U0', [1163, 1381], 'nie dotyczy', 'N', 'N'),
 ('KAPR', 'prowadzenie U0 dla chi', 0, 'jak KAPPA', [1163, 1381], 'nie dotyczy', 'N', 'N'),
]
M = open(D + 'Model.md', encoding='utf-8').read().splitlines()
def cites(num, sw):
    pat = re.compile(r'(\(%d[;,)\s]|Audyt %d\b|\b%d\b)' % (num, num, num))
    hit = [l for l in M if pat.search(l) and re.search(r'\b%s\b' % sw, l)]
    return len(hit)
ALIAS = {'KAPPA': 'U\u2080', 'KAPR': 'U\u2080', 'GAM': 'GAM', 'E0': 'Langer', 'M1': 'M1', 'G1': 'G1'}
print('== tabela')
cnt = {'W': 0, 'R': 0, 'N': 0, 'C': 0}; cite_ok = True; missing = []
for sw, eff, intro, rule, cit, enf, cH, cP in TAB:
    name = ALIAS.get(sw, sw)
    cc = [(c, cites(c, name)) for c in cit]
    ok = all(n > 0 for _, n in cc) or not cit
    cite_ok &= ok
    if not ok: missing.append((sw, [c for c, n in cc if n == 0]))
    cnt[cH] += 1; cnt[cP] += 1
    print('%-6s | %s | wprow. %s | H: %s | Ps: %s | regula: %s [%s] | egzekwowanie: %s | kat. H %s, Ps %s' % (
        sw, eff, intro or '-', vals(sw, 'H'), vals(sw, 'Ps'), rule, ', '.join('%d(%d)' % x for x in cc) or '-', enf, cH, cP))
in_tab = {t[0] for t in TAB}
print('== klucze z jobs bez wiersza w tabeli:', sorted(keys - in_tab), '; wiersze spoza kluczy jobs:', sorted(in_tab - keys))
print('== cytaty: kazdy cytowany audyt nazywa przelacznik w Model.md:', 'TAK' if cite_ok else 'NIE', missing)
# ---- S2: species constants in switch usage lines ----
SW = ['SPHI', 'AEPSI', 'SOQ', 'SSD', 'DARW', 'DSEL', 'HFC', 'ANN', 'SPS']
OK = {'0', '1', '2', '0.0', '1.0', '2.0', '0.5', '4', '5', '3', '6'}   # 3, 4, 5, 6: return codes / fprintf / RK4 weights, listed below
src = open(A + 'section-1325/local1325.cpp', encoding='utf-8').read().splitlines()
bad = []
for i, l in enumerate(src, 1):
    code = l.split('//')[0]
    if not code.strip() or not any(re.search(r'\b%s\b' % s, code) for s in SW): continue
    code_nostr = re.sub(r'"[^"]*"', '""', code)
    nums = re.findall(r'(?<![\w.])(\d+\.?\d*(?:e[-+]?\d+)?)', code_nostr)
    odd = [x for x in nums if x not in OK]
    if odd: bad.append((i, odd, code.strip()[:150]))
print('== S2: linie uzycia przelacznikow z liczbami spoza zbioru dozwolonego:', len(bad))
for b in bad: print('   :%d %s  %s' % b)
print('   (poza liniami przelacznikow: domyslne M1 1836.15267343, G1 5.5856946893 w :169 -- wejscia wodoru jako domyslne)')
print('== liczby kategorii (H + Ps, %d wierszy):' % len(TAB), cnt)
s1 = cnt['C'] == 0
s2 = len(bad) == 0
s3 = all(t[6] == 'W' and t[7] == 'W' for t in TAB if t[0] in ('ANN', 'HFC'))
Cs = ['%s (%s)' % (t[0], '/'.join(p for p, c in (('H', t[6]), ('Ps', t[7])) if c == 'C')) for t in TAB if 'C' in (t[6], t[7])]
print('== lista C:', ', '.join(Cs) or '-')
print('S1 (GLOWNA) %s; S2 %s; S3 %s' % tuple('TAK' if g else 'NIE' for g in (s1, s2, s3)))
