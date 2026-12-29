# Audit 1401: third balance of the radiation track.  Content of the balance (E1-E10) + verbatim check of every number in Model.md
# in a line that contains the number of one of the source audits (R1), completeness (R2), statuses vs table 991 (R3).
import re, sys
R = '/home/teddy/Projekty/CREM-QI/'
M = open(R + 'Model.md', encoding='utf-8').read().split('\n')

# element: (name, engine status, prototype status, [(string, [audits])])
B = [
 ('E1 ciemność stanu stacjonarnego',
  'reguła 328: orbita między fotonami nie traci energii, promieniowanie tylko fotonami z hazardu',
  'wyprowadzone przy wpisanej postaci źródła (|ψ|² pola zamiast cząstki, 877 — decyzja autora); przy źródle w cząstce pole dopłaca pełną moc Larmora (875); ciemność z długiej pamięci pola, nie z kwantyzacji (876)',
  [('orbita między fotonami nie traci energii', [1150]),
   ('praca siły prowadzenia = moc Larmora do 10⁻³', [875]),
   ('3·10⁻⁶', [877]), ('9·10⁻⁴', [877]),
   ('R = (ΓT/π)²', [876, 877]),
   ('nie z kwantyzacji', [876])]),
 ('E2 częstość emisji = (E₂ − E₁)/ħ',
  'reguła „ħ + bilans” (foton ħω = ΔE)',
  'wyprowadzone z częstości własnej pola (zapis z energią, 878) — przy zegarze S3 z ħ jako parametrem',
  [('reguła „ħ + bilans”', [1002]),
   ('0,995', [878]), ('0,998', [878]), ('0,994', [878]),
   ('częstość = E₂ − E₁ modelu do 10⁻⁵', [970])]),
 ('E3 reguła wyboru',
  'reguły przejść wpisane',
  'Δn = ±1 wyprowadzone (878); Δl = ±1 import (jawna symetria stanu s)',
  [('przejście Δn = 2 nie daje dipola', [878]),
   ('2s / 2p 2,41 bez symetrii', [981])]),
 ('E4 start emisji z czystego stanu wzbudzonego',
  'import: hazard od t = 0 (postać wykładnicza przyjęta)',
  'warunkowe: z czystego n = 2 brak startu (881); w L7 zarodki 1s wstrzykiwane (971)',
  [('bez ziarna brak dudnienia', [881]),
   ('po wstrzyknięciu zarodków 1s', [971]),
   ('postać wykładnicza przy `--emission poisson`', [1152])]),
 ('E5 czas życia 2p',
  'z elementu macierzowego fali EBK: 1,59572 ns, −1,07σ',
  'warunkowe (konstrukcja kopii): 0,94 × 1,600(4) ns statycznie, 0,92 × z zejścia, 0,976 × przy W = a₀/(2μ); inne konstrukcje 0,34–2,27 ×; F = 0 = F = 1, Ps p / o osobno w źródle',
  [('1,59572 ns, −1,07σ', [1324]),
   ('0,94 × 1,600(4) ns', [975]), ('0,92 × z zejścia', [975]),
   ('0,976 × 1,600 ns', [1156]), ('0,34–2,27 × pomiaru', [975])]),
 ('E6 kształt zaniku',
  'import: wykładniczy przyjęty (struktura „poprawnej” konstrukcji Baruta–Dowlinga)',
  'logistyczny (Crisp–Jaynes), t½ / logistyka 1,106 (wodór F = 0 = F = 1), 1,110 (p-Ps = o-Ps); wykładniczy od t = 0 — brak',
  [('1,106', [980]), ('1,110', [980]),
   ('not correct for short times', [1152])]),
 ('E7 bilans energii foton = |ΔE|',
  'reguła (foton zabiera ΔE)',
  'wyprowadzone: wodór −10,1980 eV wobec 10,1978 eV, o-Ps 5,0981 wobec 5,0979 eV',
  [('−10,1980 eV wobec linii modelu 10,1978 eV (2·10⁻⁵)', [971]),
   ('5,0981 wobec 5,0979 eV', [971])]),
 ('E8 hamowanie (elektron swobodny, widmo ciągłe)',
  'ħω(r) — znane ograniczenie kształtu widma, krawędź poprawna',
  'offline: reguła „ħ + bilans” z widma Fouriera przelotu do 4 % w granicy klasycznej; fala EBK kontinuum do 3 % do 136 eV; lokalna ω(r) silnika 0,87–10,6 ×',
  [('ħω(r)', [1002]), ('do 4 %', [1001]),
   ('do 3 % aż do E_kin = 136 eV', [1004]), ('0,87–10,6 ×', [1004])]),
 ('E9 gdzie wchodzi ħ',
  'import: skala ħ (cel 2πn, energia fotonu)',
  'import cel 2πn (zegar S3); W = a₀/(2μ); skala ħ wszędzie parametrem (1366)',
  [('**import** cel 2πn (zegar S3)', [871]),
   ('skala ħ jest wszędzie parametrem', [1366]),
   ('W = a₀/(2μ) ze wspólnym polem prowadzącym (1156)', [1156])]),
 ('E10 szerokość linii',
  'brak (linia ostra)',
  'brak: szerokość < 10⁻³ ω₂₁ niesprawdzona (986)',
  [('szerokość < 10⁻³ ω₂₁ niesprawdzona', [986])]),
]

def has_token(line, n):
    return re.search(r'(?<!\d)%d(?!\d)' % n, line) is not None

out = []
ok = tot = 0
for name, eng, pro, checks in B:
    out.append('== ' + name)
    out.append('   silnik:   ' + eng)
    out.append('   prototyp: ' + pro)
    for s, auds in checks:
        tot += 1
        lines = [i for i, l in enumerate(M) if s in l]
        hit = [i for i in lines if any(has_token(M[i], a) for a in auds)]
        good = len(hit) > 0
        ok += good
        out.append('   %s  "%s"  zrodlo %s  linie z ciagiem %d, z numerem audytu %d' % ('OK ' if good else 'BRAK', s, auds, len(lines), len(hit)))
r1 = ok == tot
r2 = all(e and p and c for _, e, p, c in B) and len(B) == 10
out.append('R1 (GLOWNA): %d / %d ciagow -> %s' % (ok, tot, 'TAK' if r1 else 'NIE'))
out.append('R2: %d elementow, kazdy z dwoma statusami i zrodlem -> %s' % (len(B), 'TAK' if r2 else 'NIE'))

# R3: statuses of table 991 rows vs this balance
def row(prefix):
    rr = [l for l in M if l.startswith(prefix)]
    assert len(rr) == 1, prefix
    return rr[0].split('|')[2].strip()
T = {'ciemność': row('| ciemność stanu zablokowanego |'),
     'przejście': row('| przejście 2 → 1: częstość, bilans |'),
     'tau 2p': row('| τ 2p wodoru, τ 2P Ps |'),
     'dl': row('| reguła Δl = ±1 |')}
mine = {'ciemność': 'wyprowadzone przy wpisanej postaci źródła',
        'przejście': 'wyprowadzone', 'tau 2p': 'warunkowe', 'dl': 'import'}
diff = 0
for k in T:
    t = T[k].replace('*', '')
    same = t.startswith(mine[k]) or (mine[k] in ('wyprowadzone', 'warunkowe', 'import') and t.split(' ')[0] == mine[k])
    if k == 'ciemność':
        same = 'postaci źródła' in t
    diff += (not same)
    out.append('R3 %-10s tabela: %-60s bilans 1401: %-45s %s' % (k, t[:60], mine[k], 'zgodne' if same else 'ROZBIEZNE'))
out.append('R3: rozbieznosci %d (przewidywane 1)' % diff)
print('\n'.join(out))
