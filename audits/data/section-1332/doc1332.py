# Audit 1332: R1 -- every result number of Artykul-prototyp.md is present verbatim in its source file.
# Each entry: (string as written in the draft, string in the source, source file).  python3 -B doc1332.py -> out/doc1332.txt
import os, io
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.normpath(os.path.join(H, '..', '..', '..'))
def rd(p): return io.open(os.path.join(R, p), encoding='utf-8').read()
DRAFT = rd('Artykul-prototyp.md'); M = 'Model.md'; A = 'Artykul.md'; V = 'audits/data/section-1331/out/review1331.txt'
L = [
 ('J-n\\le2{,}4\\cdot10^{-5}', 'J − n ≤ 2,4·10⁻⁵', M),
 ('4{,}6\\cdot10^{-6}', 'do 4,6·10⁻⁶', M),
 ('J_b\\approx1{,}542', 'J_b ≈ 1,542', M),
 ('~0,38 w górę', '~0,38 w górę', M),
 ('3{,}84\\cdot10^5$ j.a. w wodorze i $1{,}93\\cdot10^5', '3,84·10⁵ j.a. wodór / 1,93·10⁵ Ps', M),
 ('R=(\\Gamma T/\\pi)^2', 'R = (ΓT/π)²', M),
 ('15 / 15 startów', '15 / 15 startów', M),
 ('11 / 12 startów', '11 / 12 startów', M),
 ('$10^{-3}$ rad', 'nie trafia w π do 10⁻³', M),
 ('0,9983–0,9998', '0,9983–0,9998', M),
 ('1,0007–1,0012', 'precesja apsyd 1,0007–1,0012', M),
 ('$-342{,}1674$ MHz', 'BG −342,1674 MHz', M),
 ('$+0{,}0021$ MHz', 'r − BG +0,0021 MHz', M),
 ('$-0{,}7401$ wobec Darwina $-0{,}744$', 'κ₀ −0,7401 wobec Darwina −0,744', M),
 ('$-0{,}645$ z resztą $+0{,}041$', '2S −0,645, reszta +0,041', M),
 ('$6{,}6\\cdot10^{-4}$', 'do 6,6·10⁻⁴ (wodór i Ps)', M),
 ('10 969,0888 MHz = 2,733066 cm = 45,364506 µeV', '10 969,0888 MHz = 2,733066 cm = 45,364506 µeV', M),
 ('$+0{,}0438$ MHz ($2{,}9\\sigma$)', '+0,0438 MHz (2,9σ)', M),
 ('$-2{,}23\\cdot10^{-3}$', '−2,23·10⁻³', M),
 ('$=$ LO do $10^{-5}$', '= LO do 10⁻⁵', M),
 ('spin–orbita i tensor do $10^{-3}$', 'spin–orbita i tensor do $10^{-3}$', A),
 ('1 233 607 221,062 MHz = 243,020998 nm = 5,10178953 eV', '1 233 607 221,062 MHz = 243,020998 nm = 5,10178953 eV', M),
 ('$+4{,}662$ MHz, $+1{,}5\\sigma$', '+4,662 MHz, +1,5σ', M),
 ('203 392,916 MHz = 1,4740 mm = 841,1655 µeV', '203 392,916 MHz = 1,4740 mm = 841,1655 µeV', M),
 ('$+3{,}816$ MHz, $+5{,}2\\sigma$', '+3,816 MHz, +5,2σ', M),
 ('$-1{,}284$ MHz, $-0{,}6\\sigma$ (Ishida', '−1,284 MHz, −0,6σ, Ishida i in. 2014', M),
 ('18 498,422 MHz = 16,2064 mm = 76,5033 µeV | $-2{,}60$', 'ν₀ 18 498,422 MHz = 16,2064 mm = 76,5033 µeV (−2,60)', M),
 ('13 012,628 MHz = 23,0386 mm = 53,8159 µeV | $+0{,}21$', 'ν₁ 13 012,628 MHz = 23,0386 mm = 53,8159 µeV (+0,21)', M),
 ('8 626,925 MHz = 34,7508 mm = 35,6781 µeV | $-1{,}02$', 'ν₂ 8 626,925 MHz = 34,7508 mm = 35,6781 µeV (−1,02)', M),
 ('do 0,06 MHz', 'do 0,06 MHz', A),
 ('$E_2-E_1$ do $10^{-5}$', 'E₂ − E₁ do 10⁻⁵', M),
 ('$|\\Delta E|$ do $2\\cdot10^{-5}$', 'ΔE\\| do 2·10⁻⁵', M),
 ('0,34–2,27 × pomiaru', '0,34–2,27 × pomiaru', M),
 ('0,976 × 1,600 ns (F = 0 = F = 1), Ps 0,983 × 3,19 ns (QM)', '0,976 × 1,600 ns (F = 0 = F = 1), Ps 0,983 × 3,19 ns (QM)', M),
 ('$F=0$ $+2{,}1\\cdot10^{-8}$, dla $F=1$ $+1{,}0\\cdot10^{-7}$', 'F = 0 ⟨J⟩−1 +2,1·10⁻⁸, F = 1 +1,0·10⁻⁷', M),
 ('p-Ps $+1{,}6\\cdot10^{-8}$', 'p-Ps +1,6·10⁻⁸', M),
 ('o-Ps $+6{,}2\\cdot10^{-5}$', 'o-Ps +6,2·10⁻⁵', M),
 ('$-3{,}08$ MHz $=-0{,}0127$ µeV', '−3,08 MHz = −0,0127 µeV', M),
 ('$-2{,}80$ MHz\n$=-0{,}0116$ µeV', '−2,80 MHz = −0,0116 µeV', M),
 ('($-198$ MHz', '−198 MHz', M),
 ('$J=n\\cdot1{,}000544617$', 'J = n·1,000544617', M),
 ('$[10^{-8};10^{-6}]$ Ha', 'okno [10⁻⁸; 10⁻⁶] Ha', M),
 ('6 liczb (8 przy wariancie prowadzenia), 5 reguł', '6 liczb (8 przy wariancie prowadzenia [1133]), 5 reguł', A),
 ('Bornowi w 4 na 24 próbach', 'zwycięzca wśród modów startu 4/24', M),
 ('Tambasco i in., Chaos 2016 (2D siła $1/r$) | częściowo | TAK', '3. Tambasco, Harris, Oza, Rosales, Bush, Chaos 26, 103107 (2016)', V),
 ('Jamet, Drezet, Chaos 2021 (atom Bohra, pole zadane) | częściowo | NIE | częściowo', 'C1 CZESCIOWO (Coulomb 3D, jedno cialo, kolowe), C2 NIE (pole zadane', V),
 ('HQFT: Dagan, Durey, Darrow, Bush 2020–2024 | NIE | częściowo | TAK', 'C1 NIE, C2 CZESCIOWO (samozapisane pole, bez orbit atomowych), C3 TAK', V),
 ('Chaos 31, 103120 (2021)', 'Jamet, Drezet, Chaos 31, 103120 (2021)', V),
 ('Chaos 26, 103107 (2016)', 'Chaos 26, 103107 (2016)', V),
 ('PNAS 107, 17515 (2010)', 'PNAS 107, 17515 (2010)', V),
 ('Nat. Commun. 5, 3219 (2014)', 'Nat. Commun. 5, 3219 (2014)', V),
 ('Phys. Rev. Lett. 70, 1397 (1993)', 'PRL 70, 1397 (1993)', M),
]
OUT, bad = [], 0
for d, s, f in L:
    okd, oks = d in DRAFT, s in rd(f)
    bad += not (okd and oks)
    OUT.append(f'{"OK " if okd and oks else "ZLE"} szkic {"=" if okd else "BRAK"} zrodlo {"=" if oks else "BRAK"} [{f}] {s}')
OUT.append(f'R1 (GLOWNA): {len(L) - bad} / {len(L)} -> {"TAK" if bad == 0 else "NIE"}')
print('\n'.join(OUT))
os.makedirs(os.path.join(H, 'out'), exist_ok=True); io.open(os.path.join(H, 'out', 'doc1332.txt'), 'w', encoding='utf-8').write('\n'.join(OUT) + '\n')
