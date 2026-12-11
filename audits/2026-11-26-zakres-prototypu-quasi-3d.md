# Zakres prototypu dynamicznego quasi-3D

Stan na 2026-11-26, po audytach 744–788 (prototyp prowadzenia 2D) i 835–866 (postać spinu w pomiarze p814).
Szkic zakresu przyjęty przez autora; pierwszy etap (E1) to audyt 868.
**Zastąpiony** planem `audits/2026-11-30-zakres-prototypu-pola-lokalnego.md` (przyjętym przez autora 2026-11-30; pierwszy etap L1 to audyt 897). Dziennik niżej zostaje jako historia. Wątek stanów po L7: szkic `audits/2026-12-11-zakres-stanow-jako-modow-pola.md` (do przyjęcia przez autora).

Cel: obserwable wszystkich poziomów n — wybór torusa, rozszczepienia, docelowo zanik i kaskada — mają wynikać z dynamiki pola
i źródła, a nie z wpisanej energii Sommerfelda. n = 1: stabilność stanu 1S (E1), rozszczepienie nadsubtelne wodoru F = 0 / F = 1
i p-Ps / o-Ps (E4–E5), anihilacja (E5–E6); n = 2: pierwszy poziom z degeneracją l — główny test struktury subtelnej (E3); n = 3:
skalowanie 1/n³ tym samym przepisem (bramka po E3; pomiar do dobrania z cytowaniem). Każdy kanał osobno: wodór F = 0 i F = 1,
p-Ps i o-Ps; porównanie z pomiarami.

Zastrzeżenie (uwaga autora po 867): przy danym widmie pola (baza modów wiązanych, Langer, faza kaustyk −π/2 wpisane) dynamika ma
wyprowadzić wybór stanu i rozszczepienia, a nie samą dyskretność. Pytanie o przyczynę kwantowania: test przesunięcia fazy kaustyk
(czy wybrany torus idzie za fazą źródła, czy zostaje na modach), docelowo pole bez bazy modów (poza E1–E7).
Prototyp nie zastępuje produkcji i nie walczy o 0,015 MHz, dopóki nie zgadzają się rzędy i znaki.

---

## 1. Punkt wyjścia

Prototyp prowadzenia (guide770–784, offline): pole ruchu względnego rozpisane na dokładne mody wiązane 2D −1/r + β/r²; cząstka na
torusie z wag modów; źródło z zegarem fazy S/ħ i skokiem −π/2 w punktach zwrotnych (licznik kaustyk, 769).

| | stan | audyty |
|---|---|---|
| działa | wybór torusa EBK (własny mod wygrywa 269/297); mechanizm skoku = pętla lokalna (widmo napędu trafia zwycięzcę w 85 %); przy fizycznej dobroci jednomodowe 19/20 | 778–780 |
| nie działa | kaskada promienista — cztery próby; najlepiej stała norma pola, 2/5; pole napędzane przez źródło broni modu wzbudzonego | 781–784 |
| sztuczne | β/r² 10³–10⁴ razy za duże i o odwrotnym znaku (w 2D fizycznego znaku nie da się sprawdzić — m = 0 spada na centrum); dobroć ~400 razy za niska; brak spinu | 780 |

Z serii p814: z Diracem w α⁶ zgadza się tylko postać ZDC (L_T + dipol własny + czynnik BMT + pęd kanoniczny); przyczynowa postać O
jest ~55σ od Diraca w tempie apsyd (866); szum trybu O w Ps ~0,0002 MHz (865); start pierwszego rzędu wystarcza (864, 865).

## 2. Etapy

Każdy etap = osobny audyt z preregiem i bramką; następny dopiero po przejściu poprzedniego.

| etap | co dodaje | bramka |
|---|---|---|
| E1 kinematyka quasi-3D | orbita w płaszczyźnie ⊥ L, \|L\| = (l + ½)ħ (Langer); mody radialne R_{n_r,l} 3D Coulomba z (l + ½)²; energia zależy tylko od n = n_r + l + 1 | poziomy = Bohr; wybór torusa EBK co najmniej jak w 2D; stany l = 0 nie spadają na centrum |
| E2 fizyczna poprawka relatywistyczna | zamiast β/r² poprawka o fizycznym znaku i wielkości (kinematyka γ, Darwin; bez spinu) | tylko wodór: precesja apsyd zgodna z Sommerfeldem bez spinu (znak, 1 %) — w Ps (m₁ = m₂) nie ma jednociałowego Sommerfelda; wybór torusa przetrwa fizyczną małość rozszczepienia |
| E3 struktura subtelna przez więz | rozszczepienie z precesji przez zasadę I (701, 711, 767), bez spinu | przedział 2P₃/₂ − 2P₁/₂ = 10 969,045(15) MHz (Hagley i Pipkin, PRL 72, 1172 (1994)) = 45,364 µeV = 2,7331 cm bez energii Sommerfelda, najpierw do 10⁻³ (ryzyko 807). **Do przeformułowania (870):** bez spinu kinematyka Langera / Maslova (k połówkowe) daje rozszczepienie l Kleina–Gordona 29 185 MHz (2,66×), a przedział j bez spinu tylko przez całkowite k (Sommerfeld = Dirac, −0,23 %); albo E3 jako rozszczepienie l wobec KG (spójność, bez pomiaru), a przedział j dopiero z E4, albo droga k całkowitych (pole lokalne bez kaustyk) |
| E4 spin jawny | precesja Thomasa–BMT, siły spinowe jednej postaci (decyzja a) | wodór F = 0 / F = 1: Dirac w α⁴ i znak α⁶; Ps p-Ps / o-Ps: ν₀ (Gurung, PRL 125, 073002 (2020)), ν₁ (Hagena, PRL 71, 2887 (1993)), ν₂ (Sheldon, PRL 131, 043001 (2023)) co do rzędu |
| E5 pozytonium | równe masy, dwa spiny, odrzut | dwuciałowe α⁴ (Breit + anihilacja wirtualna ³S₁): ν₀, ν₁, ν₂ (o-Ps, tryplet) i rozszczepienie 1S p-Ps / o-Ps 203 389,10(74) MHz (Ritter, PRA 30, 1331 (1984)); kanał p-Ps n = 2 — pomiar do sprawdzenia; szum trybu O (865) jako dolna granica |
| E6 zanik i kaskada | ziarno zaniku z fluktuacji próżni / Weisskopf–Wigner ze stałą normą (784) / skok jako pomiar (755) | 2p wodoru 1,600(4) ns (Bickel i Goodman 1966) w skali prototypu co do rzędu; zejście przez torusy EBK z Δl = ±1 |
| E7 decyzja o produkcji | co przenieść do silnika, z wyłącznikiem | reguły 848 (bajt w bajt, walidacja 72/72) |

## 3. Decyzje

- (a) Postać spinu w E4: O z poprawkami 841 — **rozstrzygnięte przez 867** (Δ_O / Δ_Z = 1,0000 / 0,9998 w wodorze F = 0 / F = 1,
  1,002 w o-Ps; odchyłka od Diraca +5,3 / −6,9σ₂P; reszta = brakujący pęd kanoniczny Tulczyjewa, osobny audyt).
- (b) E6 nie blokuje E1–E5 (osobny tor badawczy).
- (c) Prototyp offline (osobny plik w `audits/data/section-NNN`, jak guide784); silnik dopiero w E7.
- (d) Kolejność: E1 najpierw (najtańszy; od razu odpowiada, czy l = 0 z Langerem przestaje spadać na centrum).
- (e) Etykiety kanałów od E4: wodór n ≥ 2 jako (j, F) (2P₁/₂ F = 0/1, 2P₃/₂ F = 1/2 — w stanach P F nie jest spinem pary);
  pozytonium jako (S, J) osobno p-Ps i o-Ps (S dobre dzięki parzystości C). Odpowiedniość F = 0 ↔ p-Ps, F = 1 ↔ o-Ps tylko w stanach S.

## 4. Ryzyka

- E3 może powtórzyć 807: żaden przepis precesja → przedział nie daje członu α² Diraca; wtedy struktura subtelna zostaje importem i
  trzeba to zapisać.
- Koszt modów (n_r, l) w quasi-3D; 7,8 GB RAM — jeden stan = jeden proces, `ulimit`; audyty nie równolegle.
- Fizyczna dobroć wydłuża czas ustalania (otwarte; do zmierzenia w E2).
- n = 1: stan l = 0 nie jest atraktorem prototypu — źródło wypycha układ do stanów kołowych n = 2, 3 (869); bez naprawy
  cel „wszystkie n” jest nieosiągalny.
- Pole bez potencjału (870): Bohr tylko przy polu lokalnym bez propagacji i fazie źródła ∫p·dx (bez kaustyk); zegar źródła CREM
  (lagranżjan) wymaga pola znającego E. Kandydat na osobny prototyp bez bazy modów.
- Pole lokalne (871, 872): punkty stałe zgodne z 870 i dynamicznie przyciągające z okna |N − n| ≤ 0,05 (872), ale wychwyt z odległości
  ≥ 0,1 trwa ≈ 20 × biegu (871), a stan n = 1 l ≈ 0 spada na centrum (872) przy szerokim jądrze (873: przy w = 0,05 trzyma; 874: tylko orbity prawie radialne
  n = 1 z L < ħ, reguła w / r_peri obalona); promieniowanie (875): poziomy przetrwają przy c = 137, ale stan zablokowany świeci pełną mocą Larmora;
  promieniowanie od |ψ|² (876) gasi to do (ΓT/π)², dynamicznie potwierdzone (877), ale bez przejść 2 → 1; częstość własna (878) daje linię przy (E₂ − E₁)/h tylko przy szerokim polu (w ≈ 1,8), a szerokie pole nie niszczy blokad (879, potwierdzone prospektywnie w 880), ale emisja z czystego n = 2 nie startuje, a moc linii nie rusza blokady (881), dopóki pole dopłaca energię — z kontem energii pola przejście 2 → 1 kończy się blokadą n = 1 (882; ziarno i prawo mocy zadane), a dudnienie odczytane z pola go nie startuje, bo pole pamięta tylko przebyte orbity (883); zwrot energii z pola zamyka bilans fotonu, ale przesuwa blokadę n = 1 (884) — przez przestrzał szybkiego zejścia, nie przez puste konto (885), usuwalne ograniczonym debetem pola kosztem bilansu fotonu (886), a spłata długu z promieniowania zamyka bilans poza resztą 1,6·10⁻⁵ w wodorze (887), która okazała się artefaktem okna — z oporem od energii blokady foton = |ΔE| do 7·10⁻⁷ (888), a odchyłki linii to precesja spinu na orbicie kołowej ~n⁻⁵ zamiast n⁻³ (889), na elipsach ~1/(n³L²) przy złym współczynniku i znaku (890); energię elips trzeba ekstrapolować do κ → 0 (891), a po ekstrapolacji elipsy MODE 1 leżą 2–9 % od Sommerfelda, elipsy Ps nie blokują (892) — reszta to błąd odczytu energii, a brak blokad Ps to rozpraszanie wzajemnych pól LW (893), a z poprawionym odczytem elipsy wodoru blokują przy Sommerfeldzie do 0,5 %, Ps dalej nie (894), a po zwrocie rozpraszania LW blokuje 15/18 (895), a z pełną samoreakcją wodór blokuje tylko kosztem przesunięcia 1S o −1,8 meV (896), a druga faza zegara ciągnie L ku l + ½, lecz ~300× za wolno (897); bez dynamiki przejścia i wychwytu z daleka kandydat nie zastąpi prototypu modowego.

## 5. Dziennik etapów

| etap | audyt | wynik |
|---|---|---|
| E1 | 868 | **niezaliczony**: Bohr dokładnie i bez spadku na centrum (H868k, H868l), licznik θ konieczny (bez niego 0/20), ale wybór torusa EBK 10/40 wobec 24/40 w 2D (sukces 37 %); POST HOC atraktory mieszane blisko modów, l = 0 nieodwiedzane; E2 wstrzymany do rozbicia przyczyny |
| E1 (przyczyna) | 869 | niepojedyncza: gładka faza θ poprawia przy β = 0,2 (11/20, 67 %), pogarsza przy β = −0,05; zwrot σ bez wpływu; mocniejsze tłumienie szkodzi; faza θ ≠ −π/2 niszczy wybór (wymagana faza Maslova); **l = 0 nie jest atraktorem** — wyjście do stanów kołowych n = 2, 3 |
| (rachunek) | 870 | Bohr z pętli źródło–pole tylko przy polu znającym potencjał albo polu lokalnym + faza ∫p·dx; bramka E3 do przeformułowania (Langer / Maslov bez spinu → Klein–Gordon) |
| (pole lokalne) | 871 | prototyp pola lokalnego z fazą ∫p·dx (LW, opóźniony zapis, faza momentów): 0/36 blokad przy całkowitym N w czasie biegu; POST HOC dryf do punktów stałych 870 w 53/53, porażka = czas wychwytu; l ≈ 0 bez spadku; Ps w LW spada bez pola (połowa tłumienia dipolu) |
| (pole lokalne) | 872 | starty w oknie wychwytu: **wychwyt poziomów Bohra n = 1, 2, 3** (wodór 23/24, Ps 24/24, także LW); 1S–2S −1,75·10⁻⁵ / +3,77·10⁻⁵ od pomiaru; kanały spinowe = faza momentów; **n = 1 l ≈ 0 spada na centrum**; przesunięcie −0,024 (ΓT)²/n |
| (pole lokalne) | 873 | rozbicie spadku n = 1 l ≈ 0: **przy w = 0,05 trzyma i blokuje** (wodór 2/2, Ps 2/2); siatka bez wpływu; przyczyna = skończona szerokość jądra zapisu; skalowanie b/w, p/w nie potwierdzone (n = 2 tylko powoli traci L); POST HOC kandydat w / r_peri ≈ 2,2 |
| (pole lokalne) | 874 | test reguły w / r_peri (6000 obiegów): **obalona** (7/12); spadek tylko n = 1 e ≥ 0,95 przy szerokim jądrze, n ≥ 2 nie spada; ΓT nie wyjaśnia zależności od n; blokada 8/8 tam, gdzie trzyma; ograniczenie Γ·TEND < 700 (przepełnienie) |
| (pole lokalne) | 875 | pełne tłumienie promieniste (Landau–Lifszyc + LW): **blokada n = 1, 2 przetrwa przy c = 137** (H, Ps, 4 kanały spinowe); pęka przy c = 10, przy c = 30 tylko n = 1; stan zablokowany świeci pełną mocą Larmora (pole dopłaca) — sprzeczne z doświadczeniem |
| (pole lokalne) | 876 | warunek bezpromienisty — promieniuje |ψ|² pola (pomiar): **stan zablokowany prawie ciemny**, R = (ΓT/π)² (wodór n = 1 3,8·10⁻⁶; 4 kanały spinowe); ciemność z pamięci pola, nie z kwantyzacji (n = 2 niezablokowane tak samo; n = 1 niezablokowane 3–20× jaśniej przez szew fazy) |
| (pole lokalne) | 877 | dynamika z reakcją od |ψ|² (MODE 0 + siła hamująca): **blokada n = 1, 2 trwa, pole nie dopłaca** (c = 137 i c = 10; 4 kanały spinowe), moc = R_p; brak przejścia 2 → 1 (bez pola 16 µs zamiast 1,6 ns, bez linii E₂ − E₁) |
| (pole lokalne) | 878 | częstość własna pola (kubełki energii) + skok wymuszony: **dudnienie przy (E₂ − E₁)/h, tylko Δn = 1, amplituda = przekrycie pierścieni** (wodór 0,95–0,995; 4 kanały spinowe); natężenie wykładnicze w w (tempo QM przy w ≈ 1,8); częstość na zapis przesuwa blokady o 10⁻⁵ (H878e NIE) |
| (pole lokalne) | 879 | blokady przy szerokim polu w ≈ 1,8–2 (program 878, S3): **34/34 biegów trzyma, żaden spadek** (także n = 1 e 0,95); H879o NIE formalnie (6/8 — wychwyt wodoru n = 1 ucięty), H879w TAK; POST HOC: blokada na fazie całkowitej ze spinem, po wydłużeniu wszystkie wychwyty kończą się blokadą (4 kanały spinowe) |
| (pole lokalne) | 880 | prospektywnie, C = 137, blokada na fazie całkowitej: **kołowe n = 1, 2 zablokowane 16/16 od góry i od dołu, ten sam stan** (4 kanały spinowe); e = 0,95 bez spadku; H880e NIE (wodór n = 1 e = 0,85 — wychwyt ucięty); 1S–2S wodoru −4,2·10⁻⁵ |
| (pole lokalne) | 881 | opór o stałej mocy f·P_QM na blokadę n = 2 (w = 2 / 4, C = 137): **przy mocy linii (f = 1, 10) blokada trzyma 4/4, pole dopłaca 98–99 %**; próg 10–100 (wodór), 100–300 (Ps); po zerwaniu zejście swobodne, n = 1 nie łapie |
| (pole lokalne) | 882 | prowadzenie z kontem energii pola + moc dudnienia 4f·P_QM·p₁p₂ (ziarno skokiem): **przejście 2 → 1 kończy się blokadą n = 1, 8/8 w 4 kanałach**; tempo = logistyka do 0,2 %; linia wodoru 121,5724 nm (−4,2·10⁻⁵); pole zatrzymuje 0,7–4,5 % energii |
| (pole lokalne) | 883 | moc z dudnienia pierścieni pola (wagi a₁, a₂ z harmonicznych kątowych): **brak pierścienia n = 1 po skoku — 8/8 stoi przy J ≈ 1,865**; pole pamięta tylko przebyte orbity; podłoga a₁ wyciąga z n = 2 przy dużym f; prawo 882 przy f 300 / 600: pole zatrzymuje 5,8 / 7,8 % energii (~f^−0,6) |
| (pole lokalne) | 884 | podłoga a₁ = ogon Lorentza pamięci pola (wzór do 0,3 %, ~Γ², niezależna od siatki); zwrot 2Γ·E_f: do promieniowania foton = \|ΔE\| do 3·10⁻⁸ (12/12), do cząstki niezakończony przy f 1000 / 2000 (główna B NIE, 16/20); po fakcie blokada n = 1 przesunięta przy pustym koncie (J 0,99974 / 0,99967), linia wodoru +6,6·10⁻⁴ |
| (pole lokalne) | 885 | przesunięcie blokady n = 1 nie jest własnością pustego konta (statyczna blokada d ~ 10⁻⁸; główne H i P NIE); konto względem średniej z obiegu nie usuwa przesunięcia w przejściu (0/8); po fakcie przestrzał szybkiego zejścia; zwrot do cząstki: blokada J 0,99998, linia wodoru +3,5·10⁻⁶, F = 1 − F = 0 +72 MHz |
| (pole lokalne) | 886 | prędkość lądowania ~ κ, ale przesunięcie nie jest czystym przestrzałem (główna O NIE) ani równowagą; ograniczony debet konta pola usuwa przesunięcie (główna D TAK, 4/4) z prawem d = d_B + ε/μ do 10⁻⁷; linia z poziomów wodór −4,2·10⁻⁵, foton większy od \|ΔE\| o dług ~10⁻³ |
| (pole lokalne) | 887 | spłata długu z promieniowania (zwrot 2Γ·E_f ze znakiem): blokada n = 1 w J = 1 4/4 przy dowolnie małym debecie, czas powrotu μ\|d_B\|/(2Γ·EDEB) (wodór 0,2 %); foton Ps do 5·10⁻⁶, wodór −1,6·10⁻⁵ (główna M NIE, 2/4) — opór 882 nie gaśnie na blokadzie; spłata z cząstki niezakończona |
| (pole lokalne) | 888 | opór od energii blokady n = 1 + spłata długu + bilans od TDRAG: blokada w J = 1 do 2,6·10⁻⁶, foton = \|ΔE\| do 7·10⁻⁷, dług ≤ 2,3·10⁻⁷ (główna M TAK, 4/4); niedobór 887 = artefakt okna; resztkowy opór na blokadzie (E1L ze statyki); linia wodoru −4,3·10⁻⁵, F = 1 − F = 0 −516 MHz |
| (pole lokalne) | 889 | energia blokady = Bohr(J_φ + s), s = precesja Thomasa–BMT w obiegu (wzór do 4·10⁻⁵, 24/24, ~1/c²); linia = Bohr + spin + J_φ (reszta ≤ 10⁻⁹ Ha wodór); struktura nadsubtelna modelu ~n⁻⁵ (0,415 pomiaru = arytmetyka); J_φ zależne od historii |
| (pole lokalne) | 890 | faza spinowa ~1/L² (8/8), przy równym L rozszczepienia ~n⁻³ (F = 1 − F = 0 −465,9 MHz, 3/8 Fermiego); MODE 1 kołowe = Sommerfeld do 0,3 %; elipsy: stałe przesunięcie energii niewyjaśnione, kwantowanie relatywistyczne elipsy nie wg przewidywania (główna R NIE); Ps elipsa MODE 1 bez blokady |
| (pole lokalne) | 891 | przesunięcie energii elips = składnik prowadzenia ~κ (znika przy κ = 0 do 3·10⁻¹¹, liniowe 0,5000 / 2,0004, niezależne od kroku); zależność od e niemonotoniczna (E8 po fakcie, błąd RCUT ujawniony) |
| (pole lokalne) | 892 | elipsy MODE 1 po κ → 0: Sommerfeld 1,023 (n = 1) / 1,090 (n = 2) — główna S NIE; precesja w działaniu odpada; linia 1 → 2 relatywistycznie −4,1 %; elipsy Ps nie blokują (0/18) |
| (pole lokalne) | 893 | reszta 892 = znak Darwina w energii diagnostycznej + działanie mechaniczne; po poprawce elipsy MODE 1 = Sommerfeld + poprawka dwóch ciał (wodór 0,1 % wg preregu, Ps 0,15 % po fakcie); rozpraszanie wzajemnych pól LW (Ps: połowa dipola) rozbija blokady elips Ps |
| (pole lokalne) | 894 | energia Jacksona + zegar S3 na działaniu kanonicznym (local894, EFIX 1, CANON 1): blokowane elipsy wodoru = Sommerfeld + poprawka dwóch ciał do 0,5 % bez poprawek po fakcie (bez spinu, F = 0, F = 1); elipsy Ps (p-Ps, o-Ps) nadal bez blokady, odstęp ~1/κ |
| (pole lokalne) | 895 | zwrot rozpraszania wzajemnych pól LW (XRET, pole wzajemne czasowo symetryczne do 1/c³): elipsy Ps blokują 15/18 (n = 1 wszystkie, n = 2 bez κ ×0,5), p-Ps i o-Ps jednakowo; odstęp blokady = a + S·Ė/κ (koszt fazowy); XRET poza programem bazowym do decyzji autora |
| (pole lokalne) | 896 | samoreakcja LL w wodorze (MODE 1): orbita kołowa blokuje przy każdym κ, elipsy przy ×16 (e 0,6) lub wcale (n = 2); przesunięcie blokady = S·ΔĖ/κ z S z 895 (kołowa 0,3 %, elipsy 5 % po okrągleniu orbity); koszt fazy −1802 µeV w 1S przy κ domyślnym — prowadzenie nie jest źródłem energii promieniowania |
| (pole lokalne) | 897 | plan zastąpiony; L1 nowego planu: druga faza zegara (radialna z Maslovem) ciągnie L ku l + ½, ∝ κ, ~300× za wolno; bramka L1 niezaliczona |
| (pole lokalne) | 898 | skan KAPR (300–30000·κ): L1 nadal niezaliczony — silna druga siła niszczy blokadę J (spadki, ucieczki) |
| (pole lokalne) | 899 | zwrot mocy samoreakcji wzdłuż v (SRET, MODE 1): koszt fazy znika (|Δ/P| ≤ 0,5 %, 18/18), blokady i linia = 895; elipsy powoli tracą L (siła bez mocy) |
| (pole lokalne) | 900 | zwrot samoreakcji uśredniony po obiegu (SAVG: średnia moc i moment siły): koszt fazy i wydłużanie elips znikają, blokady, L i linia = 895 we wszystkich kanałach |
| (pole lokalne) | 901 | program bazowy MODE 1 = local901 ze zwrotami (XRET, SRET, SAVG); L1 z siłą χ bez mocy: L libruje wokół l + ½ bez wychwytu, 0 trafień w każdym kanale |
| (pole lokalne) | 902 | skok energii w L1 = praca siły ψ (blokady J) wyzwolona wychwytem L przez χ; χ bez pracy |
| (pole lokalne) | 903 | skok energii w L1 nie zależy od pamięci pola ani tempa wejścia χ — funkcja stanu końcowego |
| (pole lokalne) | 904 | etap L2 quasi-3D: precesja spinu i płaszczyzny zgodna z BMT do 1,9·10⁻³ (wodór, Ps), wynik płaski bez zmian; |J| do 1,9·10⁻³ (moment siły ψ) |
| (pole lokalne) | 905 | utrata |J| w L2 od blokady ψ (przy κ = 0 zachowane do 10⁻⁹); ze spinem nieliniowo w κ |
| (pole lokalne) | 906 | L3 w MODE 1: Sommerfeld do 0,4 % / 0,3 % dla stanów zablokowanych; L = ½ bez blokady — bramka niezaliczona |
| (pole lokalne) | 907 | L = ½ w MODE 1: węższe pole nie przywraca stanów — L odpływa silniej; W = 2 zostaje |
| (pole lokalne) | 908 | blokada L zegarem χ w MODE 1: χ sam robi precesję (wsteczną), silny — spadek; bramka L3 dla L = ½ nadal niezaliczona |
| (pole lokalne) | 909 | (1, ½) z χ wygaszanym w granicy: precesja Sommerfelda do 0,5 % po fakcie (granica liniowa w q); prerejestrowany kształt √q NIE |
| (pole lokalne) | 910 | granica liniowa w q wg preregu: (1, ½) precesja Sommerfelda 1,003, energia w 1 %; (2, ½) nietrzymane przy słabej blokadzie — linii 1S–2S brak |
| (pole lokalne) | 911 | linia 1S–2S z D trafia w cel modelu do 3·10⁻⁷, ale cel Sommerfelda z L = ½ jest o 6,5·10⁻⁵ od pomiaru (Dirac: k = 1) |
| (pole lokalne) | 912 | pierwsza linia 1S–2S w celu silnika: −3,1·10⁻⁷ od pomiaru (wodór), reszta od dynamiki prototypu −0,75 GHz |
| (pole lokalne) | 913 | odchyłka stanów L = ½ (reszta linii 1S–2S) jest w orbicie swobodnej MODE 1, nie w blokadzie ψ ani granicy q → 0 |
| (pole lokalne) | 914 | odchyłka stanów L = ½ (reszta linii 1S–2S z 912) to błąd numeryczny pierwszego rzędu w kroku; bez niego szacunek linii ~10⁻⁸ od pomiaru |
| (pole lokalne) | 915 | odchyłka L = ½ to opóźnienie odczytu energii (stan po kroku zamiast chwili zdarzenia); ruch MODE 1 w wodorze poprawny do ~0,1 µeV; linia 1S–2S z orbit swobodnych 5·10⁻⁹ od pomiaru |
| (pole lokalne) | 916 | granice blokady z nowym odczytem: linia 1S–2S −8·10⁻⁸ od pomiaru, F = 1 − F = 0 w 0,05 MHz; zostaje ~1 µeV w 1S pod blokadą |
| (pole lokalne) | 917 | reszta 1S pod blokadą = L orbity ~2·10⁻⁴ ponad ½ (energia na orbicie do 0,1 µeV); linia 1S–2S przy H → 0 −3·10⁻⁸ od pomiaru |
| (pole lokalne) | 918 | start Sommerfelda poprawia orbitę swobodną (+0,22 µeV), nie blokadę; reszta 1S = równowaga blokady (J, L) ≠ (n, ½) |
| (pole lokalne) | 919 | ψ liczy obrót kątowy, χ cykl radialny; ich momenty znoszą się — stąd (J, L) ≠ (n, ½); następnie zegar ψ z poprawką precesji |
| (pole lokalne) | 920 | zegar ψ z precesją trzyma J = n; L nad ½ niesie zegar χ (Jr < ½); linia H → 0 −1,5·10⁻⁸ |
| (pole lokalne) | 921 | zegary ψ / χ to nie siły EM (tylko druk): moment magnetyczny 10⁻⁶ momentu χ; χ = stały impuls radialny ∝ KAPR; faza spinu w J = ⟨h_so⟩ T / 2π |
| (pole lokalne) | 922 | zwrot impulsu radialnego χ (CHIR) nie usuwa x_χ: granica κ, q → 0 −1,27·10⁻⁴ jak bez zwrotu; linia 1S–2S Z −2,81·10⁻⁸ (poprawa z 2S); reszta to faza zegara χ |
| (pole lokalne) | 923 | poprawka precesji w zegarze χ (RCOR): Jr − ½ −1,25·10⁻⁴ → −2,1·10⁻⁵, linia 1S–2S Z −5,3·10⁻⁹ (pierwszy raz w 10⁻⁸), F −2,8·10⁻⁸; blokada trzyma sumę akcji |
| (pole lokalne) | 924 | źródło reszty zegara ψ (J_p − n ≈ 0,15 p): proporcjonalne do precesji, nie z χ ani siatki, słabo od szerokości jądra; po fakcie opóźnienie fazy pola przez pamięć 1/GAM; linie bez zmian |
| (pole lokalne) | 925 | reszta zegara ψ nie zależy od pamięci pola (GAM ×4): zostaje definicja fazy zegara na orbicie precesującej; Jr − ½ zależy od GAM; linie bez zmian |
| (pole lokalne) | 926 | zegar ψ na zadanej orbicie: w kanałach F brak −S p w definicji (tłumaczy L_F), 1S Z −0,13 p na orbicie swobodnej; warunek zgodności fazy pola przy szerokim jądrze + niedopasowanie blokady w 1S tłumaczą y_ψ; linie bez zmian |
| (pole lokalne) | 927 | w kanałach F różnica to fizyczna faza spin-orbita elektronu (sprostowanie 926); −0,13 p w 1S nie pochodzi z XRET, LL ani członu kanonicznego; linie bez zmian |
| (pole lokalne) | 928 | −0,13 p w 1S to błąd kroku całkowania (maleje ~H³), nie zmiana L; Ps od kroku niezależne; linie bez zmian |
| (pole lokalne) | 929 | w blokadzie y_ψ ≈ +0,14 p nie jest błędem kroku; wodór zbieżny przy H/2: linia Z −2,4·10⁻⁹ od Parthey 2011, F −2,55·10⁻⁸; Ps silnie zależne od kroku (o-Ps +4,0·10⁻⁷, 2S przy H) |
| (pole lokalne) | 930 | linia o-Ps przy tym samym kroku w 1S i 2S: +3,3·10⁻⁷ od Fee 1993 (H/4), od kroku słabo zależna — odchyłka fizyczna; 1S Ps zbiega z rzędem ~1; wodór bez zmian |
| (pole lokalne) | 931 | orbita swobodna Ps grzeje się (~H²) przez niedopasowanie pracy pola LW i zwrotu XRET; błąd pierwszego rzędu 1S Ps powstaje w blokadzie; linie bez zmian |
| (pole lokalne) | 932 | poprawki zegarów RCOR / CHIR / PCOR nie niosą błędu pierwszego rzędu 1S Ps (przesuwają poziom o stałą); źródło w schemacie pola lub zdarzeniu blokady; linie bez zmian |
| (pole lokalne) | 933 | zapis pola w środku kroku (DEPT) nie usuwa błędu pierwszego rzędu 1S Ps (poziom ±0,01 µeV); w wodorze zbija zależność y_ψ od kroku; linie bez zmian |
| (pole lokalne) | 934 | chwila dotarcia zapisu (DARR) bez znaczenia (< 0,001 µeV); pole nie niesie błędu pierwszego rzędu 1S Ps; kandydat: skok MAS fazy χ bez interpolacji; linie bez zmian |
| (pole lokalne) | 935 | test skoku MAS (MAST) zaburzony przez parabolę zdarzenia przy nierównych krokach (wodór +2 µeV); skok MAS nierozstrzygnięty; linie bez zmian |
| (pole lokalne) | 936 | skok MAS (PEVT + MAST, czysty test) nie jest źródłem błędu pierwszego rzędu Ps (dE ×1,04 / ×1,11); linie bez zmian |
| (pole lokalne) | 937 | błąd kroku Ps nielokalny (równo po obiegu, rząd 2 w wielkościach blokady); dE = położenie J (−1,09) + poziom przy J (+0,53 µeV); linie bez zmian |
| (pole lokalne) | 938 | błąd kroku Ps 1S pierwszego rzędu (D rząd 0,91; +1,26 µeV przy H, ~0,31 przy H/4), w poziomie przy własnym J; położenie J rząd 2; linie bez zmian |
| (pole lokalne) | 939 | błąd kroku Ps 1S asymptotycznie drugiego rzędu (cztery kroki; rząd 1 z 930–938 przedasymptotyczny, wycofany); przy H/4 poziom 1S 0,06–0,12 µeV od granicy; linie bez zmian |
| (pole lokalne) | 940 | linia o-Ps bez błędu kroku: +3,48·10⁻⁷ od Fee 1993 (przy H/4 +3,31·10⁻⁷); odstęp fizyczny, nie numeryczny; wodór bez zmian |
| (pole lokalne) | 941 | odstęp linii o-Ps od Fee niesie dynamika blokady Ps przy własnym J (+1,86 µeV); cele prototypu i silnika zgodne; linie bez zmian |
| (pole lokalne) | 942 | część c blokady Ps to 1 % reszta znoszenia się członu kanonicznego; reakcja promieniowania jej nie niesie; bez XRET blokada Ps 1S spada; linie bez zmian |
| (pole lokalne) | 943 | człon kanoniczny skaluje się jak wzór (8 m/M Ps → wodór); część c ≈ 1 % (1S) / 9 % (2S) tego członu plus mała reszta; linie bez zmian |
| (pole lokalne) | 945 | L3 zamknięte: energia i precesja wodoru = Sommerfeld do 0,2 % na programie local923; 944 przerwany; dalej L5a |
| (pole lokalne) | 946 | L5a: Darwin stanów S z dynamiki (faza kontaktowa ψ w perycentrum) do 0,1 %, 1/n³ z liczenia przejść; linia 4–5·10⁻⁹ od Parthey; wybór stanów S otwarty |
| (pole lokalne) | 947 | L5a: kontakt tylko dla stanów S (\|Lc\| < 1); 2P bez kontaktu bajtowo; L5a bez spinu domknięte |
| (pole lokalne) | 948 | L1 diagnostyka: zegar χ przyciąga L do l + ½ ze startów poza celem (30 / 30 ku celowi, wychwyt 22 / 30, tłumienie > 300 ×); dalekie starty za wolno |
| (pole lokalne) | 949 | L1 diagnostyka: dalekie starty wychwycone przy 4 × dłuższym biegu; tempo ∝ q; dryf bez χ przy q 10 porównywalny z przyciąganiem |
| (pole lokalne) | 950 | L1 diagnostyka: dryf L bez χ = moment siły ψ (znika przy KAPPA 0), nie znika przy celu; dalej ψ bez momentu |
| (pole lokalne) | 952 | bramka L1 dosłownie: wychwyty tylko przy l + ½, n 1 ½ nie spada; orbita kołowa (e ≤ 0,1) stoi, część startów za wolna; energia MODE 0 = Bohr(J); L1 nie zaliczone dosłownie |
| (pole lokalne) | 953 | bramka L1 z zarodkiem J_r ≥ ½: blokada 11 / 12 w każdym kanale, wszystkie przy l + ½ (n 2: 2S i 2P), n 1 ½ trwa; (i)–(iii) spełnione, (iv) do autora |
| (pole lokalne) | 954 | zamknięcie L1: energia MODE 0 = Bohr(J) do 4,6·10⁻⁶, niezależna od L; (i)–(iv′) TAK w każdym kanale; L1 zamknięte |
| (pole lokalne) | 955 | L5b: kontakt nadsubtelny S jako skok fazy ψ z ⟨S1·S2⟩; Δ1S +1,6·10⁻⁴, Δ2S −1,8·10⁻³ od pomiaru, 2S/1S = 1/8 do 0,2 %; bramka nadsubtelna L5 spełniona |
| (pole lokalne) | 956 | L4 stopień 1: 2P₃/₂ − 2P₁/₂ z fazy Thomasa–BMT = 0,885 / 0,890 pomiaru (F = 0 / F = 1), znak Diraca; brak 8/9 = klasyczne ⟨1/r³⟩ |
| (pole lokalne) | 957 | L4 stopień 2: × 9/8 (kwantowe ⟨1/r³⟩) w fazie stanów P → 2P₃/₂ − 2P₁/₂ średnio 10 959,06 MHz, −9,1·10⁻⁴ od pomiaru; liniowość blokady r NIE (+9·10⁻⁴) |
| (pole lokalne) | 958 | zamknięcie L4 (bez biegów, analizy 956 / 957 bajtowo z archiwów); L4 ZAMKNIĘTE; dalej L2 (iii) „wynik L1 bez zmian” w quasi-3D |
| (pole lokalne) | 959 | L2 (iii) w MODE 1 z wychwytem: spin ⊥ płaszczyzna — wynik L1 bez zmian (fazy spinu do 1,6·10⁻⁵); spin 60° + SOF — n 2 i p-Ps bez zmian, wodór n 1 L odpływa po wychwycie przez zero (J_tot trzymane), o-Ps n 1 traci J_tot; L2 nie zamknięte |
| (pole lokalne) | 960 | rozdzielenie: sam pochylony spin trzyma wychwyt L1, sama siła spin–orbita (SOF) go niszczy; SOF z 904 dubluje energię spin–orbita z fazy L4 |
| (pole lokalne) | 961 | SOF 2 (obrót płaszczyzny bez siły w płaszczyźnie): precesja = BMT do 6,6·10⁻⁴, wychwyt L1 ze spinem pod 60° 8/8 przy 15 rad precesji; L2 ZAMKNIĘTE |
| (pole lokalne) | 962 | L6 stopień 1: anihilacja wirtualna o-Ps jako faza (współczynnik QED) → 1S p-Ps / o-Ps 203 058,49 MHz, −1,6·10⁻³ od Ritter 1984 |
| (pole lokalne) | 963 | linia 1S–2S o-Ps z kontaktem i anihilacją z dynamiki: wg preregu NIE (D ślepe na J), po fakcie +7,35·10⁻⁷ od Fee 1993 |
| (pole lokalne) | 964 | L6 n = 2: pole dipola partnera w BMT (spin–spin z dynamiki) → ν₂ o-Ps 9 681,76 MHz = 1,12 Sheldon 2023 |
| (pole lokalne) | 965 | model wektorowy w quasi-3D (SOF 2 + SSD 3D): ν₀ / ν₁ / ν₂ o-Ps 17 886 / 15 321 / 11 219 MHz = 0,97 / 1,18 / 1,30 pomiarów, kolejność jak pomiary |
| (pole lokalne) | 966 | zamknięcie L6 (bez biegów, analizy 962–965 bajtowo z archiwów); L6 ZAMKNIĘTE; dalej L7 |
| (pole lokalne) | 967 | przegląd przed L7: rekomendowany zarodek pierścienia niższej orbity (751, 878 za; SED odpada wg 753) |
| (pole lokalne) | 968 | L7 stopień 1 (tylko pomiar): kopia pola z częstością własną + zarodek 1s → linia przy ω₂₁ modelu, τ 2p wodoru 2,26 ns = 1,41 pomiaru; 2s → 1s niewzbronione |
| (pole lokalne) | 969 | orientacja zarodka 1s: duża zależność; po uśrednieniu wodór τ 1,66 ns (1,04 pomiaru, bez zbieżności w zarodku); kanały Ps nadal różne (faza spinowa w kopii?) |
| (pole lokalne) | 970 | czyste dudnienie (zarodki ±): τ 2p wodoru 2,16 ns = 1,35 pomiaru, liniowe w zarodku; kanały Ps nadal różne mimo fazy orbitalnej |
| (pole lokalne) | 971 | przejście 2p → 1s w dynamice z tempem z kopii (moment siły zachowujący J_r): ląduje w (1, ½), energia = linia, czas 1,14 × logistyki |
| (pole lokalne) | 972 | bilans zejścia 2p → 1s zamknięty do 0,25 % (licznik w 971 błędny); czynnik 1,14 → 1,09–1,12 z Ω z okresu |
| (pole lokalne) | 973 | skan C: tempo zejścia ∝ ω³\|d\|²/c³ (wykładnik 1,07 / 1,02); \|d₁₂\| zależy od chwili zapisu zarodka 1s |
| (pole lokalne) | 974 | błąd fazy kopii promieniującej (podwójne Et przy zegarze S3): zarodek 1s znoszący się; liczby tempa 968–974 do powtórzenia |
| (pole lokalne) | 975 | kopia z poprawną fazą (RADW 1): \|d₁₂\| niezależne od zrzutu i kanału; τ 2p wodoru 1,29 × pomiar; 2s → 1s niewzbronione |
| (pole lokalne) | 976 | τ 2p zależy (±25 %, niemonotonicznie) od szerokości jądra kopii; skala Ps / wodór 4,53 niezależna od jądra |
| (pole lokalne) | 977 | kopia na drobnej siatce: niemonotoniczność i skala Ps 4,53 — artefakt siatki; τ 2p wodoru 0,98 × pomiar przy jądrze a₀/(2μ); brak granicy jądra → 0 |
| (pole lokalne) | 978 | kopia z jądrem pola prowadzącego na drobnej siatce: τ 2p wodoru 0,94 × pomiar, Ps / wodór 4,02; krzywa M(q) niemonotoniczna |
| (pole lokalne) | 979 | wynik q = 1 odporny na siatkę i obcięcie (≤ 8·10⁻⁴): τ 2p wodoru 0,94 × pomiar — bramka L7 (ii) zamknięta |
| (pole lokalne) | 980 | zejście dynamiczne 2p → 1s z poprawioną kopią: τ 2p wodoru 1,045 × pomiar; czynnik dynamiki zejścia 1,1 |
| (pole lokalne) | 981 | faza kątowa kopii nie daje Δl: stan s (elipsa bez precesji w czasie pamięci) nie jest symetryczny kątowo; τ 2p zależy od fazy kopii |
| (pole lokalne) | 982 | symetria stanu s jako średnia po precesji: 2s → 1s znika (z konstrukcji), τ 2p 0,87 × pomiar; uśrednienie 2p przy fazie działania: 2,27 × |
| (pole lokalne) | 983 | faza lθ + symetria wszystkich stanów: Δl tak, τ 2p 0,35 × pomiar; τ zależy od konstrukcji kopii (0,35–2,27 ×) |
| (pole lokalne) | 984 | fala radialna kopii cos(S − π/4): węzły poprawne, τ 2p bez zmian (0,345 × pomiar); nadwyżka z profilu amplitudy kopii |
| (pole lokalne) | 985 | czynnik 1,1 zejścia to artefakt referencji (faza progu DELTA); zejście nadąża za A_dyn do 2,5 % |
| (pole lokalne) | 986 | L7 zamknięte z warunkami: τ 2p 0,92–0,94 × pomiar przy kopii z fazą działania; Δl tylko z jawnej symetrii stanu s; profil i symetria stanu do etapu budowy stanów |
| (pole lokalne) | 987 | przegląd przed L8: jedyny kandydat do silnika — Darwin stanów S z fazy (L5a); pozostałe słabsze od silnika albo z otwartą konstrukcją |
| (pole lokalne) | 988 | przeniesienie L5a nie zmienia liczb (tożsamość z importem 17) — L8 bez przeniesienia; prototyp dowodem offline |
| (stany) | 989 | przegląd: ten dokument jest zastąpiony, etap stanów bez planu; rekomendacja: stan jako mod pola (781–784) + pole lokalne — szkic do przyjęcia przez autora |
| (bilans) | 991 | bilans drogi pola lokalnego (871–990) po zamknięciu planu stanów jako modów (990): importy prototypu leżą tam, gdzie importy silnika |
