# Zakres prototypu dynamicznego — droga pola lokalnego (aktualizacja)

**Przyjęty przez autora 2026-11-30** (szkic z 2026-11-30, po audytach 871–891, pole lokalne). Pierwszy etap L1: audyty 897–898.

Zastępuje plan etapów E1–E7 z `audits/2026-11-26-zakres-prototypu-quasi-3d.md` (od audytu 897). Dziennik tamtego planu
(868–891) zostaje bez zmian jako historia. Nowe etapy oznaczone są literą L, a ich bramki są pisane od nowa.

## Cel

Cel się nie zmienia: obserwable wszystkich poziomów n mają wynikać z dynamiki pola i źródła, a nie z wpisanej energii Sommerfelda.
Chodzi o wybór stanu, rozszczepienia, zanik i kaskadę.

Każdy kanał liczymy osobno: wodór F = 0 i F = 1, p-Ps i o-Ps. Wyniki porównujemy z pomiarami z cytowaniem. Jedynym wyjątkiem są
tempa E1 wodoru, dla których odniesieniem jest dokładne tempo QM.

Prototyp nie walczy o ułamki MHz, dopóki nie zgadzają się rzędy wielkości i znaki.

Zmienia się droga. Plan 2026-11-26 zakładał bazę modów 2D/3D (prototyp prowadzenia guide770–784). Jego etap E1 nie przeszedł (868),
bo wybór torusa EBK wyniósł 10/40, a stany l = 0 nie są atraktorem (869). Od 871 pracujemy na polu lokalnym bez bazy modów. W starym
planie było ono tylko ryzykiem („kandydat na osobny prototyp”), a teraz staje się główną drogą.

---

## 1. Punkt wyjścia: co pole lokalne już daje (871–891)

Program bazowy: `audits/data/section-888/local888.cpp`, offline, silnik nietknięty.

Ustawienie odniesienia:
- zegar S3 (CLOCK 3, OMEGA 0);
- C = 137;
- Γ = 10⁻³;
- κ = −0,2 Γ²/μ;
- jądro W = 2 (wodór) i 4 (Ps), W/DX = 5.

Dla przejść dodatkowo:
- konto pola ze spłatą długu (GRET 3), debet EDEB ≥ 10⁻⁵;
- opór liczony od energii blokady (E1L);
- bilans od włączenia oporu (PSUM).

| obszar | stan | audyty |
|---|---|---|
| poziomy | blokady na fazie całkowitej J_φ = J − s są dynamicznie przyciągające (n = 1, 2, 3; od góry i od dołu, ten sam stan; 4 kanały) | 872, 879, 880 |
| ciemność | stan zablokowany prawie nie promieniuje: R = (ΓT/π)², a przy reakcji od \|ψ\|² pole nie dopłaca | 876, 877 |
| przejście 2 → 1 | kończy się blokadą n = 1 w J = 1 do 2,6·10⁻⁶; foton = \|ΔE\| do 7·10⁻⁷; dług pola ≤ 2,3·10⁻⁷; linia z poziomów = linia z fotonu | 882–888 |
| energia poziomu | E = Bohr(J_φ + s), gdzie s to precesja Thomasa–BMT w obiegu (wzór do 4·10⁻⁵, ~1/c², ~1/L²); linia = Bohr + spin + J_φ (reszta ≤ 10⁻⁹ Ha) | 889, 890 |
| relatywistyka | MODE 1 na orbitach kołowych = Sommerfeld do 0,3 %; elipsy po poprawce odczytu energii (znak Darwina, działanie kanoniczne) = Sommerfeld + poprawka dwóch ciał do 0,1–0,15 %; wzajemne pola LW rozpraszają energię (Ps: połowa dipola), stąd brak blokad elips Ps; z energią Jacksona i zegarem kanonicznym w programie (894) blokowane elipsy wodoru = Sommerfeld + dwa ciała do 0,5 % bez poprawek po fakcie, elipsy Ps dalej bez blokady; po zwrocie rozpraszania LW (pole wzajemne czasowo symetryczne do 1/c³) Ps blokuje 15/18, odstęp = a + S·Ė/κ (895); z samoreakcją LL wodór kołowy blokuje, ale koszt fazy przesuwa 1S o −1,8 meV ∝ 1/κ (896); po zwrocie mocy samoreakcji wzdłuż v koszt znika, blokady i linia = 895 (899); zwrot uśredniony po obiegu usuwa też wydłużanie elips (900) | 890, 892, 893, 894, 895, 896, 899, 900 |
| elipsy | przesunięcie energii elips to składnik prowadzenia ~κ, więc energię elips bierzemy z ekstrapolacji κ → 0 | 891 |

**Czego brakuje** (powód tej aktualizacji):

1. **Kwantowane jest tylko J.** L jest swobodne i zależy od startu (890: L_k/L0 do 0,15 %). Nie ma drugiej liczby kwantowej, a więc
   ani stanów S, ani rozróżnienia 2S i 2P.
2. **Prototyp jest płaski.** Orbita nie wybiera płaszczyzny w 3D, nie ma kierunku L ani precesji płaszczyzny.
3. **Spin daje złą strukturę:**
   - skalowanie ~1/(n³L²);
   - F = 1 − F = 0 równe 3/8 wartości Fermiego;
   - spin elektronu przesuwa linię wodoru o −84,8 GHz, a Dirac daje +30,1 GHz (przeciwny znak).
4. **Przejście ma ręczny wyzwalacz i ręczne tempo.** Jest skok TJ/NJ i prawo oporu 4f·P_QM·p₁p₂. Pole samo nie wytwarza ani
   momentu przejścia, ani częstości ω₂₁ (883).
5. **Przesunięcia J_φ zależą od historii blokady:** w linii wodoru +5 258 MHz statycznie wobec +931 MHz dynamicznie (889).

## 2. Etapy

Każdy etap to osobny audyt (lub seria) z preregiem i bramką. Następny etap ruszamy dopiero po przejściu poprzedniego.
Tor L7 jest równoległy (patrz decyzja (b)).

| etap | co dodaje | bramka |
|---|---|---|
| **L0** rdzeń (zamknięty) | blokady J, ciemność, przejście z bilansem, rozkład poziomów, MODE 1 kołowe | spełnione w 872–891 (tabela w punkcie 1); odniesienie dla dalszych etapów |
| **L1** kwantowanie L w płaszczyźnie | druga faza zegara, kątowa (apsydalna), tak by pole blokowało dwa działania, J_r i L (warunek EBK dla dwóch działań, w tym kandydat Langera L = l + ½); bez spinu, potem 4 kanały | (i) z mimośrodów startowych e ∈ [0; 0,9] blokady w dyskretnych L: rozrzut L_k < 1 % odstępu w ≥ 90 % biegów; (ii) dyskretne wartości to l + ½ (Langer) albo l + 1, zapisane w preregu jako alternatywy; (iii) stan o najmniejszym L przy n = 1 bez spadku na centrum przez ≥ 4 × czas wychwytu (ryzyko 872–874); (iv) energia = Bohr(n) niezależnie od L przy κ → 0 (MODE 0) |
| **L2** quasi-3D | płaszczyzna orbity ⊥ L w 3D; pole w płaszczyźnie orbity, która obraca się z L; spin jako wektor (BMT w 3D) | (i) bez spinu płaszczyzna stała do 10⁻⁶ rad na obieg; (ii) ze spinem precesja płaszczyzny i spinu zgodna z BMT (wzór analityczny, 1 %); (iii) wynik L1 bez zmian |
| **L3** relatywistyka dla stanów (n, L) | MODE 1 dla stanów z L1; precesja apsyd jako obserwabla | wodór bez spinu: energia (κ → 0) = Sommerfeld dla kwantowanych (n, L) do 1 %; tempo precesji apsyd = Sommerfeld (znak, 1 %); Ps tylko raport (dwa ciała, Breit) |
| **L4** struktura subtelna | rozszczepienie stanów o tym samym n i różnym L, z relatywistyką i spinem | najpierw rząd i znak, potem 10⁻³: 2P₃/₂ − 2P₁/₂ = 10 969,045(15) MHz (Hagley i Pipkin, PRL 72, 1172 (1994)) = 45,364 µeV = 2,7331 cm; przesunięcie Lamba 2S₁/₂ − 2P₁/₂ = 1 057,845(9) MHz (Lundeen i Pipkin, PRL 46, 232 (1981)) tylko jako raport (QED, nie cel) |
| **L5** spin: postać sprzężenia | zmiana sposobu, w jaki spin wchodzi w fazę (obecnie MS·Φ w zegarze), tak by stany S (L z L1) miały sprzężenie kontaktowe | wodór F = 0 / F = 1: 1S 1 420,405 751 768(1) MHz (Hellwig i in., IEEE Trans. Instrum. Meas. IM-19, 200 (1970)) i 2S 177,556 834 3(67) MHz (Kolachevsky i in., PRL 102, 213002 (2009)) do 10 %, stosunek 2S/1S = 1/8 do 1 %; linia 1S–2S F = 1 − F = 0 wobec −1 242,85 MHz; znak członu spinowego jak u Diraca |
| **L6** pozytonium | równe masy, dwa spiny, odrzut, anihilacja wirtualna | rozszczepienie 1S p-Ps / o-Ps 203 389,10(74) MHz (Ritter i in., PRA 30, 1331 (1984)) co do rzędu, potem 10 %; n = 2: ν₀ (Gurung, PRL 125, 073002 (2020)), ν₁ (Hagena, PRL 71, 2887 (1993)), ν₂ (Sheldon, PRL 131, 043001 (2023)) co do rzędu; 1S–2S 1 233 607 216,4 MHz (Fee i in., PRL 70, 1397 (1993)); blokada elipsy Ps w MODE 1 (890) |
| **L7** wyzwalacz i źródło energii przejścia (tor równoległy) | zamiast skoku TJ/NJ i prawa oporu: przejście wytwarzane przez samo pole; kandydaci: szum pola o widmie ~ω³ (SED) albo zarodek pierścienia niższej orbity, który daje dudnienie przy ω₂₁ | (i) tempo ucieczki z blokady n = 2 skaluje się jak ω₂₁³ \|d₂₁\|² (wykładnik 1 ± 0,1 w ω, Γ, C); (ii) wodór 2p → 1s: τ = 1,600(4) ns (Bickel i Goodman, Phys. Rev. 148, 1 (1966)) co do rzędu, potem 10 %; (iii) widmo oddawanej mocy wąskie przy ω₂₁ (szerokość < 10⁻³ ω₂₁), a nie świergot ω_orb; (iv) bilans L0 bez zmian (foton = \|ΔE\| do 10⁻⁶); (v) reguła Δl = ±1 dopiero po L1 |
| **L8** decyzja o produkcji | co przenieść do silnika, z wyłącznikiem | reguły 848 (bajt w bajt, walidacja 72/72) |

Pozytonium, pomiary czasów życia (raport w L7):
- o-Ps: λ = 7,0401(7) µs⁻¹ (Vallery, Zitzewitz i Gidley, PRL 90, 203402 (2003));
- p-Ps: λ = 7,9909(17) ns⁻¹ (Al-Ramadhan i Gidley, PRL 72, 1632 (1994)).

## 3. Decyzje

- **(a)** Program bazowy to linia `local871 → … → local888`; każdy etap to nowy plik w `audits/data/section-NNN`, z kontrolą bajtową
  wobec poprzednika przy wyłączonych nowych opcjach.
- **(b)** L7 nie blokuje L1–L6. Bramka L7 (v) (Δl = ±1) czeka na L1.
- **(c)** Prototyp pozostaje offline; silnik dopiero w L8.
- **(d)** Kolejność: L1 najpierw. Od kwantowania L zależą L2–L6 i reguła wyboru w L7.
- **(d′)** (2026-12-01, decyzja autora przed audytem 904) L2 rusza równolegle z L importowanym (warunek startu). Do czasu zaliczenia L1 bramka L2 (iii) „wynik L1 bez zmian” jest zastąpiona przez (iii′) „płaskie wyniki L0 bez zmian”; po zaliczeniu L1 (iii) wraca.
- **(d″)** (2026-12-02, decyzja autora po audytach 911–912, w trakcie 913) **L5 przed L4.** Uzasadnienie: bramka L4 (2P₃/₂ − 2P₁/₂) nie zależy od stanów S (Darwin zerowy przy l ≥ 1, orbita Langera L = 3/2 = środek multipletu Diraca), ale wymaga poprawnego znaku i współczynnika sprzężenia spin–orbita (dziś 3/8 Fermiego i zły znak, 889–890), czyli L5; raport Lamba 2S₁/₂ − 2P₁/₂ (4,375 µeV) wymaga stanu 2S przy poziomie Diraca (bez Darwina 2S leży 90,5 µeV pod 2P₁/₂) i bez odchyłki stanu L = ½ (911–912: 2S −11,0 µeV). Kolejność: (1) domknięcie L3 (913 i ewentualnie źródło odchyłki stanów L = ½); (2) **L5a** kontakt stanów S w fazie — najpierw część bez spinu: Darwin z dynamiki zamiast importu 17/21 (wodór 1S 175,1 GHz, 2S 21,9 GHz, stosunek 2S/1S = 1/8 do 1 %; wspólna gęstość |ψ(0)|² z kontaktem nadsubtelnym, 713/718), potem część spinowa z bramkami L5 (1S 1 420,4 MHz, 2S 177,56 MHz do 10 %, F = 0 i F = 1 osobno); (3) **L5b** znak i współczynnik spin–orbity jak u Diraca; (4) **L4** z bramką bez zmian i raportem Lamba przy poprawnym stanie 2S. Bramki L4 i L5 bez zmian; zmienia się tylko kolejność i podział L5 na a / b.
- **(d‴)** (2026-12-08, decyzja autora po audytach 942–943) **L3 zamknięte (945).** Audyt 944 przerwany. Bramka L3 spełniona na programie local923 (energia i precesja wodoru = Sommerfeld do 0,2 %). Resztki pozytonium (część c — ułamek członu Darwina–Breita dwóch ciał, 942–943; o-Ps +3,48·10⁻⁷ od Fee) przechodzą do L5a / L6 jako wejście, nie jako cel L3. Otwarte: y_ψ → L5, x_χ → L1. Dalej: L5a.
- **(d⁗)** (2026-12-09, wg preregu 953; decyzja autora w sprawie (iv) przed audytem 954) **L1 zamknięte (953 + 954). Zarodek ruchu radialnego jako warunek początkowy L1:** start L = (n − ½)√(1 − e²), czyli J_r ≥ ½ (warunek Maslova; orbita kołowa J_r = 0 nie odpowiada żadnemu stanowi). Z nim punkty (i)–(iii) bramki L1 spełnione (953). Punkt (iv): reguła 952 NIE (|E/E_B − 1| do 2,4·10⁻⁴ przez trzymanie J), po fakcie E = Bohr(J) do 4,6·10⁻⁶ niezależnie od L — punkt (iv) przepisany na (iv′) energia = Bohr przy faktycznym J (E_B(J) = −μ/(2J²)), niezależnie od L, progi bez zmian; (iv′) TAK (954). Trzymanie J, zejście q → 0 (dryf ψ 950, PSIP 951), krok Ps — wejścia dla późniejszych etapów. W L2 wraca (iii) „wynik L1 bez zmian” w miejsce (iii′).
- **(e)** Prototyp modowy (guide770–784, 868–869) jest zamrożony: E1 w starym planie niezaliczony i zamknięty. Wyniki 778–780 (wybór
  torusa przez pętlę lokalną) i licznik kaustyk −π/2 (869: faza Maslova wymagana) są wskazówką dla L1.
- **(f)** Energia poziomów eliptycznych: zawsze ekstrapolacja κ → 0 (891), osobno w każdym kanale.
- **(g)** Etykiety kanałów zostają z decyzji (e) starego planu:
  - od L1 wodór n ≥ 2 jako (n, L, j, F);
  - pozytonium jako (S, J);
  - odpowiedniość F = 0 ↔ p-Ps i F = 1 ↔ o-Ps obowiązuje tylko w stanach S.

## 4. Ryzyka

- **L1:** jeden zegar fazy kwantuje tylko J (890). Druga faza może nie dać się zbudować tak, by pole lokalne ją pamiętało. Wtedy L
  pozostanie importem i trzeba to zapisać. Licznik kaustyk z 869 wskazuje kierunek, ale w 868 nie wystarczył. Stan po 897–898: druga
  faza jest pamiętana i przyciąga, ale przy słabej sile za wolno, a przy silnej niszczy blokadę J (siła wykonuje pracę).
- **L1:** spadek stanów o małym L przy n = 1 (872–874: przy szerokim jądrze spadają tylko orbity prawie radialne). Jeśli stan S
  ma L = ½ (Langer), może być na granicy.
- **L2:** koszt. Pole w obracającej się płaszczyźnie jest tanie, pełne pole 3D nie (7,8 GB RAM; jeden stan = jeden proces,
  `ulimit -v`).
- **L4–L5:** obecne sprzężenie spinu ma zły znak i współczynnik 3/8 Fermiego (889–890). Bez zmiany postaci w L5 struktura
  subtelna i nadsubtelna nie przejdą bramek, nawet przy poprawnym L.
- **L7:** skala tempa. Γ = 10⁻³ ustala sztywność blokady, a A ≈ 1,5·10⁻⁸ j.a. jest pięć rzędów mniejsze. Szum, który otwiera
  orbitę we właściwym tempie, może zaburzać położenie poziomów (do sprawdzenia w bramce (iv)).
- **Ogólne:** przesunięcia J_φ zależą od historii (889). Każda linia musi podawać historię blokady (statyczna albo po przejściu).

## 5. Dziennik etapów

| etap | audyt | wynik |
|---|---|---|
| L0 | 871–896, 899–901 | rdzeń, patrz punkt 1; 892–893: elipsy MODE 1 = Sommerfeld + poprawka dwóch ciał po poprawce odczytu energii (reszta 892 była błędem diagnostyki); 894: energia Jacksona i zegar S3 na działaniu kanonicznym w programie (local894, EFIX 1, CANON 1), elipsy wodoru = Sommerfeld + dwa ciała do 0,5 %; 895: rozpraszanie LW to jedyna przyczyna braku blokad Ps (zwrot XRET: 15/18), blokada płaci za rozpraszanie błędem fazy; do decyzji: zwrot czy rozpraszanie fizyczne (czas życia Ps, po spinach), samoreakcja w wodorze (L3 / L6); 896: samoreakcja LL — prowadzenie pokrywa promieniowanie wodoru tylko z kosztem fazy −1,8 meV w 1S (reguła a + S·Ė/κ ilościowo), więc energia promieniowania musi wracać niefazowo albo stan związany nie promieniuje; 899: zwrot mocy samoreakcji wzdłuż v (SRET) usuwa koszt fazy we wszystkich kanałach (|Δ/P| ≤ 0,5 %), blokady i linia = 895; zostaje siła bez mocy, która sekularnie wydłuża elipsy (wodór n = 1 ~4·10⁶ j.a.); 900: zwrot uśredniony po obiegu (średnia moc i moment siły, SAVG) usuwa i koszt fazy, i wydłużanie (~10⁶×) — blokady, L i linia = 895 we wszystkich kanałach; XRET + SAVG kandydatem do programu bazowego (decyzja autora); 901: przyjęte — program bazowy MODE 1 = local901 z EFIX 1, CANON 1, XRET 1, LL 1, SRET 1, SAVG 1 |
| L1 | 897 | **niezaliczony**: druga faza zegara (radialna, Maslov −π/2 w punktach zwrotnych, drugie pole χ, KAPR = κ) — 0 trafień w L = l + ½ we wszystkich kanałach (wodór Z / F = 0 / F = 1, Ps Z / p-Ps / o-Ps); blokują tylko orbity kołowe; po fakcie L ciągnięte ku l + ½ w 56/56 biegach eliptycznych, ∝ κ, czas dojścia ~5·10⁶ j.a. (~300× za wolno); zegar kątowy przy tym samym znaku odpycha; dalej skan KAPR |
| L1 | 898 | **niezaliczony** (skan KAPR = 300 / 3000 / 30000·κ): 0 trafień w każdym kanale (wodór Z / F = 0 / F = 1, Ps Z / p-Ps / o-Ps); druga blokada ustala J_r = n_r + ½ szybko, ale siła χ wykonuje pracę i przesuwa J — przy 3000·κ 56/56 biegów spada lub ucieka; okna siły brak; dalej (do decyzji autora): siła χ bez mocy (⊥ v), hierarchia blokad |
| L1 | 901 | **niezaliczony** (siła χ bez mocy, ⊥ v_rel, CHIP 1; q 300 / 3000 / 30000): 0 trafień w ramieniu głównym w każdym kanale (wodór Z / F = 0 / F = 1, Ps Z / p-Ps / o-Ps); przy q ≤ 3000 J zostaje (n = 1, 2 bez STOP), q 30000 spada 16/16; po fakcie L libruje wokół l + ½ bez tłumienia (wodór n = 1 ±0,075, Ps ±0,105), średnie 0,497 / 1,477 (wodór); q 300: 3 trafienia w wodorze; skok energii przy wychwycie (−8,4·10⁻⁴, nie krok, nie κ) — źródło otwarte; dalej (do decyzji autora): tłumienie libracji, źródło skoku |
| L1 | 902 | diagnostyka (bez zmiany fizyki): skok energii przy wychwycie L to praca siły ψ (blokady J), nie χ — 13/13 biegów, każdy kanał (wodór Z / F = 0 / F = 1, Ps Z / p-Ps / o-Ps), ~−10 meV w n = 1; wyzwala go wychwyt L, rośnie z q; odstęp L od l + ½ jest własnością χ; dalej (do decyzji autora): pamięć pola ψ (skan Γ, adiabatyczne KAPR), ψ bez mocy |
| L1 | 903 | skan Γ i narastanie siły χ (KRAMP): skok energii nie zależy od tempa wejścia χ (0,995–1,004, każdy kanał: wodór Z / F = 0 / F = 1, Ps Z / p-Ps / o-Ps) i rośnie przy krótszej pamięci pola — hipoteza opóźnienia odrzucona; skok to funkcja stanu końcowego (nowa równowaga blokady ψ przy sile χ); dalej (do decyzji autora): działanie i energia przy stałej χ bez ψ, ψ bez mocy, inny kształt χ |
| L1 | 948 | **diagnostyka basenu** (local923, q 100, starty L_s 0,4 / 0,6 (n 1), 0,7 / 1,0 / 1,3 / 1,7 (n 2)): główna c NIE (wychwyt 4 / 6 wodór Z / F = 0 / F = 1, 5 / 6 Ps p-Ps / o-Ps), ale ruch ku celowi 30 / 30 i tłumienie libracji > 300 × w wychwyconych, J − n ≤ 6·10⁻⁴ — zegar χ jest atraktorem L (cel nie jest wpisany; import tylko startowego E0); brak wychwytu tylko dla startów dalekich (1,0; 1,7 w wodorze) — skala czasu; kontrola bez χ dryfuje do 0,035 (źródło otwarte) |
| L1 | 949 | **skala czasu wychwytu** (local923): główna t TAK — 8 / 8 dalekich startów (n 2 L_s 1,0 wszystkie kanały, 1,7 wodór) wychwyconych do 3/2 przy 2,4·10⁵ j.a., J − n ≤ 2,4·10⁻⁵; q TAK — tempo przyciągania liniowe w q (wykładnik 1,02–1,14 w wodorze Z / F = 0 / F = 1 i Ps p-Ps / o-Ps), czas ∝ 1/q; dryf bez χ niezależny od q (do 6·10⁻⁷ / j.a.) przy q 10 porównywalny z przyciąganiem — warunek granicy q → 0 (źródło otwarte) |
| L1 | 950 | **źródło dryfu L bez χ** (local923, KAPR 0): główna p TAK — przy KAPPA 0 dryf znika (wodór Z / F = 0 / F = 1 ≤ 0,3 %, Ps p-Ps / o-Ps ≤ 2 %): to moment siły ψ; n NIE tylko w Ps (błąd kroku rzędu 2), w wodorze niezależny od H; c NIE — dryf przy celu (wodór n 2 L ½ +1,3·10⁻⁶ / j.a.), własny punkt równowagi L ψ (n 2 wodór 1,0–1,3, Ps 0,7–1,0) — χ równoważy ψ, zejście q → 0 przy obecnym ψ niemożliwe; dalej ψ bez momentu |
| L1 | 951 | **przerwany decyzją autora** (plan: ψ bez momentu siły, PSIP — siła ψ rzutowana na r, z pełną regresją L3; gotowe 0 / 100): przebudowa z powodu resztki (dryf przy q → 0), której bramka L1 wprost nie wymaga; dalej 952 — bramka L1 dosłownie; PSIP zostaje jako wejście, gdyby (i) albo (iv) padły przez moment ψ |
| L1 | 952 | **bramka L1 dosłownie** (local952 = local923 + zatrzymanie po wychwycie, dynamika bez zmian; e 0 / 0,1 / 0,5 / 0,9 przy n 1 i n 2; MODE 0 przy celu; 86 biegów): główna i NIE (wodór Z / F = 0 / F = 1 5 / 8, Ps p-Ps / o-Ps 6 / 8, w tym 3 zamrożenia e 0 / 0,1 liczone jako „l + 1”); l NIE dosłownie, każdy wychwyt rzeczywisty przy l + ½; m TAK (n 1 ½ trzyma ≥ 4 t_cap); e NIE wg reguły (do 2,4·10⁻⁴), po fakcie E = Bohr(J) do 4,6·10⁻⁶, niezależnie od L; **L1 nie zaliczone dosłownie**: orbita kołowa bez punktów zwrotnych nie ma fazy χ, część startów za wolna; dalej do autora (e ≥ e_min / zarodek J_r = ½ / faza χ przy v_r = 0) |
| L1 | 953 | **bramka L1 z zarodkiem J_r ≥ ½** (local952 bez zmian, start L = (n − ½)√(1 − e²), e 0–0,9 przy n 1 i n 2; 61 biegów): główna i TAK (11 / 12 w każdym kanale: wodór Z / F = 0 / F = 1, Ps p-Ps / o-Ps; jedyny brak n 1 e 0,9 — start poniżej RCUT), l TAK (wszystkie przy l + ½; n 2 oba stany 2S i 2P), m TAK (n 1 ½ ≥ 4 t_cap), s, h, b TAK; **punkty (i)–(iii) spełnione**; (iv) z 952 do decyzji autora |
| L1 | 954 | **zamknięcie L1** (bez biegów, archiwa 952 / 953; (iv) przepisane decyzją autora na E / E_B(J), progi bez zmian): r TAK (odtworzenie bajtowe), główna e TAK (\|E/E_B(J) − 1\| ≤ 4,6·10⁻⁶, różnica (2, ½) − (2, 3/2) ≤ 4,6·10⁻⁶ w wodór Z / F = 0 / F = 1, Ps p-Ps / o-Ps); (i)–(iv′) TAK w każdym kanale — **L1 zamknięte** |
| L2 | 904 | quasi-3D (D3, SOF, TILT; MODE 0; L importowane — zmiana decyzji (d)): (iii′) wynik płaski bez zmian do 0 w 6 kanałach (wodór Z / F = 0 / F = 1, Ps Z / p-Ps / o-Ps); (i) płaszczyzna bez spinu stała (z konstrukcji); **(ii) precesja spinu i płaszczyzny = BMT do 1,9·10⁻³** (wodór i Ps, n = 1, 2, kąty 30/60/90°); reguła dodatkowa |J| do 10⁻³ NIE w 2/22 (do 1,9·10⁻³, moment siły ψ); formalnie niezaliczony przez tę regułę — decyzja autora |
| L2 | 905 | test |ΔJ| ∝ κ: utrata |J| maleje z κ (przy k ¼ reguła j spełniona), ale ze spinem nieliniowo (główna K NIE: wyraz stały 12–23 %); po fakcie przy κ = 0 |J| zachowane do 10⁻⁹ — utrata w całości od blokady ψ; do decyzji autora: przyjąć L2, dalej L3 z κ → 0 |
| L3 | 906 | MODE 1 dla (n, L = l + ½), L importowane: bramka niezaliczona (H906w, s, a, l NIE) — stany L = ½ (e ≥ 0,87, r_p 0,13 < W 2) bez blokady, J i L odpływają; stany zablokowane (2, 3/2), (3, 5/2) = Sommerfeld do 0,4 % (energia) i 0,3 % (precesja) w Z / F = 0 / F = 1 (Ps (2, 3/2) też); dalej: stany L = ½ (W, DX, TEND) |
| L3 | 907 | L = ½ przy węższym polu W 1 / 0,5: blokada J lepsza, ale L odpływa silniej (n = 1 do +60 %), S i A NIE w Z / F = 0 / F = 1; (3, 3/2) przy dłuższym biegu w 1 %; W = 2 zostaje; do decyzji: L3 dla L ≥ 3/2 albo blokada L w MODE 1 |
| L3 | 908 | blokada L zegarem χ bez mocy w MODE 1: silne χ — spadek na jądro, słabe — L z dryfem; precesja wsteczna od siły χ (−1,3 / −5,5 × Sommerfeld), (2, 3/2) zepsute; energia Z (1, ½) przy q 300 w 0,12 %; H908h, s, a NIE; do decyzji: L3 dla L ≥ 3/2 albo podwójna ekstrapolacja κ, q → 0 |
| L3 | 909 | podwójna ekstrapolacja κ, q → 0 dla (1, ½): L trzymane przy q 30–300, odchyłka precesji maleje z q; główne S, A NIE w prerejestrowanym kształcie √q (1,012 / 1,82); po fakcie wkład χ liniowy w q — precesja wodoru 1,005, Ps 0,999, energia wodoru ~0,9 % głębiej; dalej: prereg z granicą liniową, n = 1 i 2 |
| L3 | 910 | granica liniowa w q (10 / 30 / 100) dla (1, ½), (2, ½), (2, 3/2): (1, ½) precesja 1,003, energia 1,009 (T w Z / F = 0 / F = 1); (2, 3/2) energia 1,008 T, precesja 0,936 N; (2, ½) nietrzymane przy k 0,5 / 1 — h, q, a, s NIE; linii 1S–2S brak (po fakcie: z E_k odchylone przez J_tot ≠ n); dalej: (2, ½) z k 2 / 4 / 8, linie z D |
| L3 | 911 | (2, ½) z k 2 / 4 / 8: L trzymane przy k 4 i 8, wkład χ liniowy w q; granica: precesja 0,940, energia 1,075 (−11 µeV) — a, s NIE; linia 1S–2S z D = cel do 3·10⁻⁷, ale cel L = ½ ≠ Dirac (+6,5·10⁻⁵ wobec pomiaru; k = 1: +2,9·10⁻⁶ = Lamb); dalej: decyzja o celu stanów S |
| L3 | 912 | cel jak w silniku (bez biegów): R_ref prototypu = część klasyczna silnika do 2·10⁻⁷; z importami silnika (Darwin / k = 1, Lamb, nadsubtelna) linia 1S–2S Z −3,06·10⁻⁷, F = 0 / F = 1 −3,6·10⁻⁷ od pomiaru — reguła linii TAK; energia (2, ½) 1,075 NIE; dalej: źródło odchyłki stanów L = ½ |
| L3 | 913 | orbita swobodna przy stałej χ bez ψ (60 biegów): skok pod blokadą = ω (J0 − J_swob) 9/9 (Kepler; ΔJ od startu orbity, χ tylko 1/2100–1/200) — główna K TAK; e, q, p NIE; orbita swobodna q 0 ma odchyłkę stanów L = ½ jak granice (1S −8,73, 2S −11,12 µeV) — r NIE; dalej: rozkład tej odchyłki w dynamice MODE 1 |
| L3 | 914 | rozkład odchyłki orbity swobodnej (90 biegów): krok o połowę → odchyłka o połowę (1S −8,73 → −4,32, 2S −11,25 → −5,53 µeV); H → 0 = bez LL (+0,09 / +0,19 µeV); główna l NIE formalnie (2S −1,3·10⁻³); odchyłka L = ½ to artefakt kroku przy mocy LL ze zwrotem SAVG; dalej: odczyt energii w chwili zdarzenia / H → 0, przeliczenie 909–912 |
| L3 | 915 | odczyt energii w chwili zdarzenia (przełącznik tylko-druk EEV, 45 biegów): odchyłka L = ½ znika przy obu krokach (1S +0,11, 2S +0,17 / +0,13 µeV) — była opóźnieniem odczytu, nie dynamiką; główna e NIE formalnie tylko przez (2, 3/2) (podłoga 0,1 µeV); linia 1S–2S z orbit swobodnych +5,3·10⁻⁹ od Parthey (Z, F = 0, F = 1); Ps: błąd kroku w dynamice; dalej: granice 909–912 z EEV, potem L5a |
| L3 | 916 | granice blokady 910 / 911 z odczytem EEV (135 biegów, kontrola bajtowa 135 / 135): 2S i (2, 3/2) w celu do 0,2 µeV, 1S +0,95 / +1,22 µeV (Z / F) — główne s, l NIE; linia 1S–2S Z −8,1·10⁻⁸ (było −3,1·10⁻⁷), F −1,04·10⁻⁷; F = 1 − F = 0 −1 242,894 MHz (TAK); reszta = składnik 1S pod blokadą (+0,84 / +1,11 µeV ponad orbitę swobodną); dalej: rozkład reszty 1S (917), potem L5a |
| L3 | 917 | rozkład reszty 1S pod blokadą (85 biegów: orbita swobodna przy J = n, q 1 / 3, krok H/2): główna j NIE (Z T, F N), q NIE (nasycenie), n NIE (H/2 −0,26 µeV); po fakcie reszta = położenie orbity (L − ½ ~ +2·10⁻⁴, J − n), energia wobec R_ref(J, L) do 0,1 µeV; linia 1S–2S z H → 0 Z −3,0·10⁻⁸, F −5,3·10⁻⁸; dalej: blokada z celem L = ½ (918a) albo χ / ψ wobec sił EM (918), potem L5a |
| L3 | 918 | start z momentem Sommerfelda (918a, 150 biegów, kontrola 5 / 5): orbita swobodna w celu do 0,22 µeV (a TAK); granice blokady bez zmian, 1S +0,92 / +1,19 µeV — główne s, l NIE (Z −8,05·10⁻⁸; H → 0 −3,2·10⁻⁸); po fakcie blokada nie pamięta startu: (J, L) osiada przy (n + 6·10⁻⁵, ½ + 2·10⁻⁴); dalej: warunek fazy ψ / χ z precesją (919), potem L5a |
| L3 | 919 | fazy zegarów i bilans momentów (tylko druk, 20 biegów, kontrola 20 / 20): ψ trzyma fazę źródła na obrót kątowy (główna a TAK, y_ψ ≤ 1,5·10⁻⁵), χ nie trzyma fazy radialnej (x_χ do −1,5·10⁻⁴); moment χ = −moment ψ co do 0,1–1 % (t TAK); równowaga (J, L) = przeciąganie dwóch zegarów rozsuniętych precesją; dalej: zegar ψ z poprawką precesji (920), potem L5a |
| L3 | 920 | zegar ψ z poprawką precesji (140 biegów, kontrola 5 / 5): J_p − n ≤ 1,5·10⁻⁵ (główna j TAK); L, momenty bez zmian; 1S +0,65 / +0,92 µeV — główne s, L NIE (Z −6,3·10⁻⁸; H → 0 −1,5·10⁻⁸); po fakcie reszta = zegar χ, Jr = ½ + x_χ; dalej: porównanie ψ / χ z siłami EM (921), potem poprawka χ, L5a |
| L3 | 921 | ψ / χ wobec sił EM i momentów (tylko druk, 25 biegów, kontrola 5 / 5 + 20 / 20): bilanse domknięte; główna m NIE (moment magnetyczny 10⁻¹²–10⁻¹⁰ wobec χ 10⁻⁶), e NIE, r NIE (impuls radialny χ 58–593 × B, 0,03–0,32 × spin–orbita); po fakcie faza spinu w J_tot = ⟨h_so⟩ T / 2π, I_χ ∝ q; dalej: poprawka χ (zwrot impulsu radialnego) albo q → ∞, potem L5a |
| L3 | 922 | zegar χ bez średniego impulsu radialnego (CHIR, 95 biegów, kontrola 5 / 5): zwrot działa (≤ 2·10⁻⁶), blokada trzyma; x NIE (x_χ 1S −1,0..−1,6·10⁻⁴), l NIE, j TAK; główna s NIE (1S +0,57 / +0,83 / +0,84 µeV), główna L NIE (Z −2,81·10⁻⁸, F −5,1·10⁻⁸), f TAK (−1 242,08 MHz); po fakcie granica κ, q → 0 x_χ bez zmian (−1,27·10⁻⁴); dalej: poprawka fazy χ albo idealna siła więzów, potem L5a |
| L3 | 923 | zegar χ z poprawką precesji (RCOR, 95 biegów, kontrola 5 / 5): a TAK (suma odczytów −5·10⁻⁶), główna r NIE o włos (Jr − ½ −2,06·10⁻⁵, było −1,25·10⁻⁴), j TAK; główna s NIE (1S Z +0,25 ✓, F +0,52 µeV), główna L NIE (Z −5,3·10⁻⁹ ✓, F −2,8·10⁻⁸), f TAK (−1 243,48 MHz); po fakcie blokada trzyma J_p + Jr = n + ½, reszta = −y_ψ; dalej (do autora): źródło y_ψ, RCOR dla spinu, seria H/2, potem L5a |
| L3 | 924 | źródło y_ψ = J_p − n (local923 bez zmian; ramiona W, DX, KAPR, C; 70 biegów, kontrola 5 / 5): główna c TAK (y_ψ ∝ p: R +0,163 wobec +0,150 przy precesji ×0,23), główna w NIE (R 0,136 / 0,150 / 0,173 dla W 1,6 / 2 / 3), a TAK (nie χ), d TAK (nie siatka); po fakcie thps ≈ −p/GAM, y_ψ za opóźnieniem fazy pola z pamięcią; dalej (do autora): ramię GAM, poprawka ψ o opóźnienie pola, RCOR dla spinu, potem L5a |
| L3 | 925 | pamięć pola (GAM 5·10⁻⁴ / 2·10⁻³, local923 bez zmian; 35 biegów, kontrola 5 / 5): t TAK (opóźnienie fazy pola ∝ 1/GAM), główna g NIE (R +0,160 / +0,150 / +0,156 — y_ψ nie z pamięci pola), główna c NIE; po fakcie Jr − ½ i stała blokady zależą od GAM; dalej (do autora): test zegara ψ na zadanej orbicie Sommerfelda, RCOR dla spinu, blokada a GAM, potem L5a |
| L3 | 926 | zegar ψ na zadanej orbicie (tylko druk; F: orbita swobodna 10 biegów, Q: rachunek zgodności coh926.py): k NIE (kołowa ✓, wąskie jądro −0,41 — Q bez werdyktów), l TAK, f NIE (1S Z −0,13 p, F −0,63 p, 2S Z 0, F −0,50 p); po fakcie granica wąska −½, w F brak −S p (tłumaczy L_F z 923), blokada 1S obok zgodności o ~p; dalej (do autora): poprawka definicji, niedopasowanie blokady 1S, PCOR z m_eff, potem L5a |
| L3 | 927 | źródło −0,13 p i skład fazy spinu (tylko druk, orbita swobodna, 42 biegi, kontrola 2 / 2): h NIE (dryf bez XRET), s TAK (w F faza spin-orbita elektronu — sprostowanie 926), główna z NIE, a NIE (żadna siła nie rusza −0,13 p), c TAK; dalej (do autora): (L − L_c) θ̇ i krok H/2, decyzja o spin-orbita w stanach S, potem L5a |
| L3 | 928 | zmiana L w obiegu a krok (tylko druk, orbita swobodna, local928 z LTH, 27 biegów, kontrola 2 / 2 i 10 / 10): h TAK, główna n TAK (−0,13 p maleje ~H³ do −0,002 p), główna c NIE (błąd w obu składnikach); −0,13 p to rachunek; dalej: blokada 923 przy H/2 i H/4 (czy y_ψ i linie zbiegają), akumulator wyższego rzędu, potem L5a |
| L3 | 929 | krok w blokadzie 923 (tylko druk; H/2 pełna siatka 1S, H/4 q 10 k 1; 51 biegów, kontrola 1 / 1): h TAK, główna y NIE (y_ψ ≈ +0,14 p niezależne od kroku), r TAK, główna s TAK (E1S −0,03 µeV), główna L NIE (Z −2,4·10⁻⁹ ✓, F −2,55·10⁻⁸), f TAK; Ps ~H²; dalej (do autora): seria kroku Ps 1S / 2S, źródło y_ψ w blokadzie, spin-orbita w S, H/2 bazowy, potem L5a |
| L3 | 930 | seria kroku Ps (tylko druk; 1S H/4, 2S H/2 i H/4 pełne siatki; 53 biegi, kontrola 1 / 1): h TAK, główna c NIE (1S Ps rząd ~1, 2S rząd 2), y TAK, główna L NIE (o-Ps +3,31·10⁻⁷ od Fee 1993 przy H/4, H → 0 ~+3,9·10⁻⁷ — nie krok); dalej (do autora): błąd pierwszego rzędu w 1S Ps, rozkład linii o-Ps wobec QED, y_ψ w blokadzie wodoru, spin-orbita w S, potem L5a |
| L3 | 931 | błąd pierwszego rzędu w 1S Ps (tylko druk; orbita swobodna z archiwum 928 + przełączniki NX / NL / NB / NC przy H i H/2; 17 biegów, kontrola 1 / 1): h TAK, główna f NIE (orbita swobodna: rząd 2, ~18× większy, grzanie przez pracę pola LW), główna a NIE; błąd pierwszego rzędu w blokadzie; dalej (do autora): przełączniki w blokadzie Ps, dyskretyzacja pracy LW, y_ψ wodoru, spin-orbita w S, potem L5a |
| L3 | 932 | błąd pierwszego rzędu w blokadzie Ps 1S a poprawki zegarów (tylko druk; przełączniki RCOR 0 / CHIR 0 / PCOR 0 przy H i H/2, q 10, trzy κ; 37 biegów, kontrola 1 / 1): h TAK, główna a NIE (dE ×1,00 / ×0,95 / ×1,00); poprawki przesuwają poziom o stałą; dalej (do autora): interpolowany depozyt pola, zdarzenie blokady, praca LW, y_ψ wodoru, spin-orbita w S, potem L5a |
| L3 | 933 | błąd pierwszego rzędu w blokadzie Ps 1S a zapis pola w środku kroku (local933 = local923 + DEPT; Ps przy H i H/2, wodór przy H; 22 biegi, kontrola 1 / 1): h TAK, główna d NIE (dE ×0,99), w TAK (wodór ≤ 0,01 µeV); w wodorze DEPT zbija y_ψ/p przy H do wartości H/2; dalej (do autora): chwila dotarcia zapisu, zdarzenie blokady, praca LW, y_ψ wodoru, spin-orbita w S, potem L5a |
| L3 | 934 | błąd pierwszego rzędu w blokadzie Ps 1S a chwila dotarcia zapisu (local934 = local933 + DARR; Ps przy H i H/2, wodór przy H; 22 biegi, kontrola 1 / 1): h TAK, główna a NIE (dE ×1,001), w TAK; pole nie niesie błędu; dalej (do autora): skok MAS fazy χ w interpolowanej chwili zwrotu, praca LW, y_ψ wodoru, spin-orbita w S, potem L5a |
| L3 | 935 | skok MAS fazy χ w chwili zwrotu (local935 = local934 + MAST; Ps przy H i H/2, wodór przy H; 22 biegi, kontrola 1 / 1): h TAK, główna m NIE (dE ×4,25 / ×1,72), w NIE (+2,1 – +2,4 µeV) — artefakt paraboli zdarzenia przy nierównych krokach, test nierozstrzygnięty; dalej (do autora): MAST z parabolą dla nierównych odstępów, rozkład błędu w obiegu, granica κ → 0, praca LW, y_ψ wodoru, spin-orbita w S, potem L5a |
| L3 | 936 | skok MAS fazy χ z parabolą zdarzenia dla nierównych odstępów (local936 = local935 + PEVT; kontrola C ≤ 0,0005 µeV, wodór z powrotem w bazie; 27 biegów): b, c, h, w TAK, główna m NIE (dE ×1,04 / ×1,11) — skok MAS nie jest źródłem błędu; dalej (do autora): rozkład błędu w obiegu, granica κ → 0, praca LW, y_ψ wodoru, spin-orbita w S, potem L5a |
| L3 | 937 | rozkład błędu kroku po fazie obiegu (local937 = local936 + PHB, tylko druk; 19 biegów, 18 / 18 bajtowo jak archiwa): r NIE (położenie J −1,09, poziom przy własnym J +0,53 µeV), p NIE (perycentrum 4,5 %), h NIE wg litery (wada miary) — siła ψ zmienia się z krokiem równo po obiegu, rząd 2; dalej (do autora): seria κ przy H/4, κ 0,25, praca LW, y_ψ wodoru, spin-orbita w S, potem L5a |
| L3 | 938 | rząd błędu kroku Ps 1S z H, H/2, H/4 (program local923 bez zmian; 5 biegów, K bajtowo): p TAK (położenie J rząd 2,19), j NIE (poziom przy J = 1 niemonotoniczny); D rząd 0,91; po fakcie błąd rzędu 1 (+1,26 µeV przy H) w poziomie przy własnym J, części rzędu 2 się znoszą; dalej (do autora): κ 0,25 przy H/2 / H/4, rozkład rzędu 1 na ⟨Eev⟩ i μ/2J², krok H/8, praca LW, potem L5a |
| L3 | 939 | krok H/8 w blokadzie Ps 1S (program local923 bez zmian; 7 biegów, K bajtowo): o NIE (2 / 6), s NIE, a NIE (źle postawiona); po fakcie błąd kroku asymptotycznie rzędu 2 (X₀ + b h² + c h³ do ≤ 0,001 µeV), rząd 1 z 930–938 wycofany; E₀₀ p-Ps +7,935, o-Ps +8,137 µeV; dalej (do autora): H/16, linie z procedurą h → 0 potem κ → 0, praca LW, potem L5a |
| L3 | 940 | linia Ps 1S–2S z granicami w kolejności h → 0, κ → 0, q (bez biegów; 114 biegów z archiwów): r, v, s TAK, L NIE — o-Ps +3,48·10⁻⁷ (+429,4 MHz, +1,776 µeV) od Fee 1993, niepewność rachunku ~0,4 MHz; odstęp fizyczny; dalej (do autora): wodór tą procedurą, rozkład linii o-Ps na części, praca LW, potem L5a |
| L3 | 941 | rozkład linii o-Ps (tylko druk): r, e TAK, d TAK (c) — odstęp +429 MHz = silnik +12, cel +11, położenie −42, dynamika przy własnym J +449 MHz (+1,86 µeV), jednakowo p-Ps / o-Ps, w wodorze 60–130 razy mniej; dalej (do autora): rozkład c na siły, skalowanie ze stosunkiem mas, 3S, potem L5a |
| L3 | 942 | rozkład c na siły (przełączniki): b TAK, h NIE (bez XRET blokada 1S spada), m TAK, f NIE — reakcja promieniowania ≤ 0,002 µeV; bez członu kanonicznego c × 97 (1S) / × 12 (2S): c to 1 % reszta znoszenia; ramię Darwina puste z konstrukcji (błąd preregu); dalej (do autora): człon kanoniczny w wodorze i przy H2, XRET częściowe, stosunek mas |
| L3 | 943 | człon kanoniczny w wodorze i przy H2: b, h, s TAK (stały w kroku do 0,2 %), w NIE (1S: maleje 3,4 × silniej niż c) — K(wodór) = 8 (m/M) K(Ps) do 0,2 %; c ≈ ε|K| + c0 (ε 0,010 / 0,091, c0 ≲ 0,08 µeV); dalej (do autora): wodór h → 0 z CANON 0, stosunek mas, XRET częściowe |
| L3 | 944 | **przerwany** decyzją autora (3 / 61 biegów, bez analizy): wodór h → 0 z CANON 0 — ściganie reszty c należy do L5a / L6; dalej: zamknięcie L3 (945) |
| L3 | 945 | **zamknięcie L3** (bez biegów, archiwum 923, program local923): s TAK (energia (1, ½) 0,9996–0,9998, (2, ½) 0,9983–0,9985 Sommerfelda), główna a TAK (precesja 1,0007–1,0012) w Z / F = 0 / F = 1; r NIE wg litery (zła wielkość w regule, po fakcie zgodne); Ps raport: energia 0,98 / 0,86, precesja 0,998 / 0,986; **bramka L3 spełniona — L3 zamknięte**; dalej L5a (decyzja (d‴)) |
| L5a | 946 | **Darwin stanów S z dynamiki** (local946: faza ψ −π/C² przy każdym perycentrum): główna d TAK — ΔE/ΔE_c 1S 0,9996–1,0000, 2S 1,0004–1,0007, 8·2S/1S 1,0008–1,0009 w Z / F = 0 / F = 1 (wodór 1S 175,085 GHz, 2S 21,902 GHz wobec 175,093 / 21,887); j TAK (ΔJ = 1/(2C²) do 4·10⁻⁴); ruch bez zmian do 1,5·10⁻⁴; Ps raport 0,992–0,994; linia po fakcie 4–5·10⁻⁹ od Parthey; **bramka L5a (bez spinu) spełniona**; otwarte: wybór stanów S (przed L4), współczynnik π/C² wejściem |
| L5a | 947 | **wybór stanów S** (local947: kontakt tylko gdy \|Lc\| < 1, klasyczne l = 0): główna z TAK — (2, 3/2) 0 kontaktów, bajtowo jak bez kontaktu w Z / F = 0 / F = 1 i p-Ps / o-Ps; stany S bajtowo jak 946; margines Lc ≤ 0,502 / ≥ 1,4998; bez wyboru P przesunięte jak 2S (0,9994–1,0021); **L5a bez spinu domknięte**; wybór dziedziczy import L (L1); przed L4 granica q → 0 dla (2, 3/2) |
| L5b | 955 | **kontakt nadsubtelny stanów S** (local955 = local947 + HFC: skok fazy ψ −2π·ΔJ·⟨S1·S2⟩ na perycentrum S, ΔJ = (2/3)g₁g₂μ²/(m₁m₂C²), ⟨S1·S2⟩ +¼ / −¾ — decyzja autora; + SPS: bez MS·Ω w zegarze w stanach S; 73 biegi): b, z, h, j TAK; główna f TAK — wodór F = 0 / F = 1: Δ1S 1 420,637 MHz (+1,6·10⁻⁴ od Hellwig 1970), Δ2S 177,238 MHz (−1,8·10⁻³ od Kolachevsky 2009), 8Δ2S/Δ1S 0,998, znak +; linia F = 1 − F = 0 −1 243,40 wobec −1 242,85 MHz; Ps (raport) Δ1S = 0,571 Ritter 1984 (kontakt 4/7, anihilacja L6); **bramka nadsubtelna L5 spełniona**; znak członu spinowego dla l ≥ 1 → L4 |
