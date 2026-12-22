# Przegląd otwartych wątków silnika i prototypu (audyt 1251, bez biegów)

Stan: drzewo 66fb58ea. Źródła: Model.md (lista audytów, sekcja 10, bilans 1234, tabela stanu prototypu), Artykul.md § 4.1–4.2, git log.

## A. Silnik produkcyjny

| pozycja | stan | audyty |
|---|---|---|
| ostatnia zmiana kodu silnika | import #25 rozszerzony na mion (1161), walidacja autora PASS 72/72; wcześniej import #26 nadsubtelnej S wodoru (1148) | 1148, 1161 |
| otwarte w zakresie modelu (sekcja 10) | brak od 1015 (Tulczyjew 993–997, część parzysta 1011, szum postaci O 1012, zapadanie n = 1 1015 — zamknięte) | 992, 1011, 1012, 1015 |
| import odłożony: QED mα⁷ poziomów Ps | nie wprowadzony; wiodący ln²α: 1S–2S ok. +1,2, HFS ok. −0,9, n = 2 ok. +0,16 MHz (szacunek z sekcji 10) | 1014 |
| import odłożony: #26 (nadsubtelna) dla mionu | odłożony — koło z m_μ/m_e (stosunek mas w CODATA pochodzi głównie z HFS mionu); reszta HFS mionu +0,90 MHz | 1160, 1161 |

Obserwable silnika z resztą > 1σ (tabele 1234 / Artykul § 4.2): HFS 1S Ps +5,17σ (Ritter 1984), ν₀ −4,28σ (Gurung 2020), 1S–2S o-Ps +1,43σ (Fee 1993), ν₂ −1,12σ (Sheldon 2023); wodór: τ(3p) −2,4σ wobec BG66 (jak QM — kaskady w pomiarze), τ(3s) / τ(4s) +1,67σ / +1,50σ (jak QM), Lamb +1,4σ, τ(4p) +1,35σ (jak QM), rozgałęzienie F′ −1,41σ (waga jest importem). Wszystkie reszty Ps > 1σ to rzędy QED, których silnik nie ma (mα⁷) albo napięcia teoria–pomiar; reszty wodoru > 1σ są takie same jak QM.

## B. Prototyp (tor 1116, pole lokalne)

| pozycja | stan | wpływ na linię | kanał | audyty |
|---|---|---|---|---|
| α⁶ toru Ps bez spinu: znak, 2S, 2P, skala a | zamknięte: znak = definicja blokady χ; z RCAN 1 2S = Darwin, 2P −0,05 MHz (granica), skala a = fizyka toru | brak (α⁶ import) | bez spinu | 1241–1249 |
| reszta α⁶ toru 1S Ps (+0,39 α², 2,4 MHz przy C 137) | otwarta, zawężona: nie zegar, nie KAPPA, nie numeryka, nie para LL + SAVG; skalowanie α⁶ = 1. rząd w 1/c⁴; sprostowanie 1250: pola LW nie mają niezachowawczego członu 1/c⁴ (różnica opóźnione − symetryczne ma tylko rzędy nieparzyste), więc zostaje odczyt (definicje energii i działania w rzędzie 1/c⁴) albo zachowawczy człon 1/c⁴ LW poza założeniami twierdzenia 1243 (np. przez blokadę, która nie jest dokładnie warunkiem na działania Darwina); człon PCOR mechaniczny jest rzędu α⁴ względnie — pomijalny (prereg 1244) | brak (α⁶ import) | bez spinu | 1243, 1246, 1250 |
| reszta dynamiki 2P₁/₂ wodoru (+0,020 MHz) | tor zamknięty bramką (1173); kandydaci XRET i magnetyczna część LW, udział XRET nierozstrzygnięty (1176) | linia 2P toru +2,9σ (z QED silnika +1,3σ) | F = 0 / F = 1 | 1172, 1173, 1176, 1240 |
| rozrzut bez spinu (0,117 MHz, wodór) | źródło otwarte | rozrzut odczytu | bez spinu | 1171 |
| reguła spinu dla ruchomego źródła (Ps, odrzut poza SPHI) | otwarta w literaturze (brak kwantowania torusów z fazą spinu dla dwóch ruchomych ciał) | linie Ps prototypu z importem #18 | p-Ps / o-Ps | 1139 |
| HFS 2P₁/₂ wodoru w torze | zły znak (prototyp bez sprzężenia spinu protonu w 2P); dwie fazy Keppelera NIE, import 22 zostaje | wiersz Artykul § 4.2 | F = 0 / F = 1 | 1127, 1149 |
| τ 2p wodoru w torze (1,5614 ns, −9,65σ) | warunkowe (konstrukcja kopii L7) | czas życia prototypu | F = 0 = F = 1 | 1156 |
| zanik wykładniczy z pola | import (Barut–Dowling: ansatz; L7 ma tempo, nie kształt) | — | — | 1151, 1152 |
| siła prowadzenia U₀ | niewyprowadzona, warunkowa; linia nie zależy od U₀ w oknie | — | — | 1103, 1158, 1163 |

## C. Kryterium następnego etapu (prereg)

Pozycja w zakresie modelu, niezamknięta, dotykająca obserwabli z resztą > 1σ albo zadeklarowanego importu:

- w zakresie modelu (silnik): **brak** (od 1015);
- prototyp: jedyna pozycja z resztą obserwabli > 1σ to linia 2P wodoru toru (+2,9σ; z QED silnika +1,3σ) — tor zamknięty bramką 2 × niepewność w 1173, reszta dynamiki +0,020 MHz; pozostałe otwarte pozycje prototypu nie zmieniają linii;
- zadeklarowane importy odłożone: **mα⁷ Ps** (dotyka HFS 1S +5,17σ i 1S–2S +1,43σ) i **#26 mionu** (koło z m_μ/m_e).

Wynik: w zakresie modelu brak pozycji spełniającej kryterium; następny krok to decyzja autora o imporcie (mα⁷ Ps) albo zamknięcie fazy.
