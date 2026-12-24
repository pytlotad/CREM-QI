# Przegląd otwartych wątków silnika i prototypu po seriach 1272–1292 (audyt 1293, bez biegów)

Stan: drzewo d53ce530. Źródła: Model.md (lista audytów, akapity 1272–1292, sekcja 10, tabela importów), przegląd 1271, Artykul.md, git log `modules/`.

## A. Silnik produkcyjny

| pozycja | stan | audyty |
|---|---|---|
| zmiany kodu od 1271 | import #27 (polaryzacja próżni e⁺e⁻ Uehlinga z gęstością QM i rozmiar protonu) dla μ⁻p, zmiana domyślna; rozszerzony na μ⁺μ⁻ (bez rozmiaru); logarytmy mα⁷ stanów S Ps w imporcie #24 (ln² wszystkich S, ln HFS 1S); każda zmiana z regresją 12/12 i walidacją autora PASS 72/72 | 1289, 1290, 1291 |
| import odłożony: QED mα⁷ poziomów Ps | **zamknięty** — wprowadzone części logarytmiczne (jedyne pełne w literaturze); część bez logarytmu niepełna w literaturze, poza silnikiem (niepewność ok. 0,5 MHz) | 1014, 1251, 1271, 1291 |
| liczba osobnych importów silnika | 8 (#1, #5, #10, #11, #24, #25, #26, #27); wcześniej 7 | 1177, 1181, 1289 |
| otwarte w zakresie modelu (sekcja 10) | brak od 1015 | 1015, 1251, 1271 |

## B. Prototyp (tor 1116, pole lokalne) — stan po 1272–1285

| pozycja | stan | wpływ na linię | kanał | audyty |
|---|---|---|---|---|
| reszta dynamiki 2P₁/₂ wodoru (+0,020 MHz) | bez zmian: tor zamknięty bramką; poprawka J z 1263 w wodorze −1,6·10⁻⁴ MHz — bez wpływu (szacunek 1271 potwierdzony) | linia 2P toru +2,9σ (z QED silnika +1,3σ) | F = 0 = F = 1 | 1172, 1173, 1272 |
| basen n przy starcie i od dołu | **zamknięte**: start między poziomami dryfuje ku najbliższemu, J_b ≈ 1,542; model pierścienia odtwarza tempa do 1,2 %; przesunięcie 1,54 to cecha konstrukcji (opóźnienie zapisu TAUF) | brak | wodór i Ps | 1273, 1274, 1275 |
| wątek fazy: κ, Barut–Zanghi, fala materii | **zamknięte**: κ zdegenerowane z α bez spinu, kalibrowane pomiarem ze spinem (κ = 1 + 10⁻⁵); reguła „faza = S/ħ” importem niesionym przez falę materii | brak | bez spinu / ze spinem | 1276, 1277, 1278, 1280, 1282 |
| szum punktu zerowego w L7 | **zamknięte**: nie daje tempa A, jonizuje 71–92 % orbit n = 2; zasada III zostaje importem | — | wodór | 1279 |
| orbita radialna Ps | **zamknięte**: reguła = prawdopodobieństwo na przejście przez styk, zgodne z pomiarem do 1,5·10⁻⁴ | brak (inny zapis σv·ρ(0)) | p-Ps / o-Ps osobno | 1281 |
| echo fali Comptona jako prowadzenie | **zamknięte**: grzebień co π ƛ_C, nie wybiera J = nħ; R1 NIE wg litery | brak | — | 1285 |
| rozrzut bez spinu (0,117 MHz, wodór) | bez zmian: źródło otwarte | rozrzut odczytu | bez spinu | 1171 |
| reguła spinu dla ruchomego źródła | bez zmian: otwarta w literaturze; linie Ps toru z importem #18 | linie Ps z importem | p-Ps / o-Ps | 1139 |
| HFS 2P₁/₂ wodoru w torze | bez zmian: zły znak, import 22 zostaje | wiersz Artykul § 4.2 | F = 0 / F = 1 | 1127, 1149 |
| τ 2p wodoru w torze | bez zmian: warunkowe | czas życia prototypu | F = 0 = F = 1 | 1156 |
| siła prowadzenia U₀ | bez zmian: warunkowa; linia nie zależy od U₀ w oknie | — | — | 1158, 1163 |

Podsumowania bez nowych liczb: reguła C w #11 (1283; dopisek 1290 o spójności spinu), Zeeman w bilansie (1284).

## C. Pary egzotyczne (1286–1292)

| para | stan | kanały | audyty |
|---|---|---|---|
| μ⁺μ⁻ (prawdziwe mionium) | prognoza przed obserwacją: τ para 0,6053 ps / orto 0,6870 ns (brak kanału e⁺e⁻; τ bez zmian z konstrukcji po #27), 1S–2S orto 1055,3166 / para 1055,4688 eV, 2P − 2S 52,908 meV; pomiaru brak | para / orto osobno | 1286, 1290 |
| μ⁻p (wodór mionowy) | Lamb 201,321 meV wobec 202,3706(23) (−1,05 meV, −0,52 %; część bez R_p −0,48 %): brak Källéna–Sabry, QED mionu, wyższego odrzutu — import nie zadeklarowany; HFS 2S 22,832 meV wobec 22,8089(51) (+4,5σ, +0,10 %) — od 1287 „w granicach dziedziny”, import nie zadeklarowany | 2S F = 0 / F = 1 | 1287, 1288, 1289 |
| p p̄ (protonium) | EM silnika = skalowanie Ps (Kα 9,368 keV); przesunięcie silne 712,5(20,3) eV (35σ; ³S₁ 22σ, ¹S₀ 5,9σ), szerokość 1054(65) eV (silnik 2,4 meV), szerokości 2P 38(9) / 489(30) meV — **poza modelem** (oddziaływanie silne), bez importu | ¹S₀ / ³S₁ osobno | 1292 |

## D. Obserwable silnika z resztą > 1σ

- Ps (po 1291): HFS 1S +3,50σ wobec Ritter 1984 (−1,22σ wobec Ishida 2014 — pomiary niezgodne między sobą); ν₀ o-Ps −4,55σ (Gurung 2020; pomiar − pełna teoria QED 4,5σ, 1052); 1S–2S o-Ps +1,81σ (Fee 1993); ν₂ o-Ps −1,30σ (Sheldon 2023), +1,55σ (Hagena 1993). Wszystkie to napięcia teoria–pomiar albo część mα⁷ bez logarytmu.
- Wodór: jak w 1271 (τ(3p), τ(3s), τ(4s), τ(4p) jak QM; Lamb +1,4σ; rozgałęzienie F′ — waga importem).
- Mion (μ⁺e⁻): HFS 1S −0,07 (bez zmian od 1253).
- μ⁻p: Lamb −1,05 meV (≫ σ = 0,0023 meV), HFS 2S +4,5σ — dziedzina importów QED i struktury protonu, import nie zadeklarowany.
- p p̄: przesunięcie i szerokości — oddziaływanie silne, poza modelem.

## E. Kryterium następnego etapu (prereg)

Pozycja w zakresie modelu, niezamknięta, dotykająca obserwabli z resztą > 1σ albo zadeklarowanego importu:

- silnik, w zakresie modelu: **brak** (od 1015);
- prototyp: jedyna obserwabla z resztą > 1σ to nadal linia 2P wodoru toru (+2,9σ; z QED silnika +1,3σ), zamknięta bramką w 1173 (1272: poprawka J bez wpływu); pozostałe otwarte pozycje linii nie zmieniają albo są warunkowe;
- zadeklarowane importy odłożone: **brak** (mα⁷ Ps zamknięty w 1291).

Wynik: w zakresie modelu **brak** pozycji spełniającej kryterium.

Poza kryterium (do decyzji autora): reszty μ⁻p w dziedzinie importów QED — Lamb −1,05 meV (Källén–Sabry, poprawki QED mionu, wyższy odrzut; kompilacja teorii przy pomiarze Antognini 2013) i HFS 2S +4,5σ (struktura protonu: promień Zemacha, polaryzowalność). Import tych liczb byłby nowym importem (#28 albo rozszerzeniem #27); HFS 2S wymaga przy tym wejść ze struktury protonu, mierzonych w innych eksperymentach.

## F. Artykul.md — zdania stanu niezgodne z 1283–1292 (poprawione w 1293)

| miejsce | było | poprawka | audyt źródłowy |
|---|---|---|---|
| streszczenie | „silnik ma siedem osobnych importów” | osiem (od [1289] #27) | 1181, 1289 |
| § 4.3, HFS 1s Ps | „jedna pętla (człon α⁶ ln α, +0,019 GHz, pominięty)” | jedna pętla, od [1014] pełny rząd mα⁶ (z tym członem), od [1291] logarytmy mα⁷ | 1014, 1291 |
| § 4.3, poziomy | Ps tylko blok mα⁵ [720] | dopisane mα⁶ [1014], logarytmy mα⁷ [1291]; μ⁻p polaryzacja próżni #27 [1289, 1290] | 1014, 1289, 1290, 1291 |
| § 5.4, tabela | wiersz #24–#26 bez rozszerzeń; brak #27 | wiersz #24–#26 z mα⁶ / mα⁷; nowy wiersz #27 | 1014, 1288, 1289, 1290, 1291 |
| § 5.4, „Razem” | „silnik ma 7 osobnych importów” | 8 (od [1289]) | 1289 |
| § 6, punkt 4 | Lamb tylko Ps i wodór | dopisany μ⁻p: polaryzacja próżni par elektronowych jako import #27 z gęstością QM | 1287, 1288, 1289 |
| § 6, nowy punkt 10 | brak | oddziaływanie silne (protonium) poza modelem | 1292 |
| wnioski | „HFS 1s do 6·10⁻⁶” | 1,2·10⁻⁵ wobec Ishidy po logarytmach mα⁷; zdanie o parach egzotycznych | 1286, 1289, 1290, 1291, 1292 |
