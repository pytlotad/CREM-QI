# Przegląd otwartych wątków silnika i prototypu po seriach 1251–1270 (audyt 1271, bez biegów)

Stan: drzewo fa8d99f0. Źródła: Model.md (lista audytów, sekcja 10, tabela stanu prototypu, bilans 1234), przegląd 1251, Artykul.md, git log `modules/`, `crem_interactions.cpp`.

## A. Silnik produkcyjny

| pozycja | stan | audyty |
|---|---|---|
| zmiany kodu od 1251 | import #26 (nadsubtelna S, Eides 2019) rozszerzony na mion, zmiana domyślna: HFS 1S mionu 4463,302751 MHz, teoria − pomiar −36 ± 546 Hz przy masie niezależnej od HFS; regresja 12/12, walidacja autora PASS 72/72; przełącznik tylko-wydruk `CREM_CAPTURE_PHASE` (faza przy wychwycie) | 1252, 1253, 1260 |
| import odłożony: #26 dla mionu | **zamknięty** — koło z m_μ/m_e rozplątane stosunkiem mas z μ_μ/μ_p (Liu 1999, +5 ppb), import wprowadzony | 1252, 1253 |
| import odłożony: QED mα⁷ poziomów Ps | nadal nie wprowadzony; wiodący ln²α: 1S–2S ok. +1,2, HFS ok. −0,9, n = 2 ok. +0,16 MHz (szacunek z sekcji 10) | 1014, 1251 |
| otwarte w zakresie modelu (sekcja 10) | brak od 1015 | 1015, 1251 |

Obserwable silnika z resztą > 1σ (jak w 1251, bez zmian w Ps): HFS 1S Ps +5,17σ wobec Ritter 1984 (−0,6σ wobec Ishida 2014), ν₀ o-Ps −4,28σ (Gurung 2020), 1S–2S o-Ps +1,43σ (Fee 1993), ν₂ o-Ps −1,12σ (Sheldon 2023); wodór: reszty > 1σ takie same jak QM (τ(3p), τ(3s), τ(4s), τ(4p), Lamb +1,4σ, rozgałęzienie F′ — waga jest importem). Mion: HFS 1S z −0,07 (było +0,90 MHz bez #26). Wszystkie reszty Ps > 1σ to rzędy QED, których silnik nie ma (mα⁷), albo napięcia teoria–pomiar.

## B. Prototyp (tor 1116, pole lokalne)

| pozycja | stan po 1252–1270 | wpływ na linię | kanał | audyty |
|---|---|---|---|---|
| odchyłka toru Ps bez spinu od Sommerfeld(μ) + BG | **zamknięte**: definicja blokady χ + dokładny Darwin dwóch ciał; po poprawce odczytu J reszty 1S +0,004, 2S +0,041 κ; w liniach pominięta (wariant A) | brak | bez spinu (p-Ps = o-Ps z konstrukcji) | 1243, 1244, 1263, 1266, 1268 |
| reszta α⁶ toru 1S (+0,39 α² w 1251) | **zamknięte — błąd odczytu J** (kinetyczne L w poprawce precesji); nie z pól LW (1261), torus właściwy (1262); wniosek 1246 odwołany | brak | bez spinu | 1256, 1261, 1262, 1263 |
| reszta 2P Ps bez spinu po poprawce J | **zamknięte bramką**: −0,394 κ = +0,074 MHz, ale oscylacja blokady w oknie 0,05–0,36 MHz — nierozdzielcza | brak (wariant A) | bez spinu | 1248, 1269 |
| linie Ps toru + QED (ν₀, ν₁, ν₂, singlet, 1S–2S, HFS 1S, τ) | **zamknięte**: wariant A (LO z toru + α⁵ + mα⁶ CMY), stałe spinowe 2P bez skali 1/C² — równe silnikowi do 0,06 MHz | jak silnik | o-Ps / p-Ps osobno | 1264, 1265, 1266, 1267, 1270 |
| reszta dynamiki 2P₁/₂ wodoru (+0,020 MHz) | bez zmian: tor zamknięty bramką; udział XRET nierozstrzygnięty; czy poprawka J z 1263 dotyczy wodoru — niesprawdzone (różnica L_kan − L_kin pochodzi z członu Darwina z prędkością partnera, w wodorze tłumionego przez m_e/M_p — szacunek, nie wynik) | linia 2P toru +2,9σ (z QED silnika +1,3σ) | F = 0 / F = 1 | 1172, 1173, 1176 |
| rozrzut bez spinu (0,117 MHz, wodór) | bez zmian: źródło otwarte | rozrzut odczytu | bez spinu | 1171 |
| reguła spinu dla ruchomego źródła (Ps, odrzut) | bez zmian: otwarta w literaturze; linie Ps toru z importem #18 | linie Ps z importem | p-Ps / o-Ps | 1139 |
| HFS 2P₁/₂ wodoru w torze | bez zmian: zły znak, import 22 zostaje | wiersz Artykul § 4.2 | F = 0 / F = 1 | 1127, 1149 |
| τ 2p wodoru w torze | bez zmian: warunkowe (konstrukcja kopii L7) | czas życia prototypu | F = 0 = F = 1 | 1156 |
| chwila emisji i zanik wykładniczy | **zamknięte jako import**: reguła fazowa w jednym stanie nie daje zaniku wykładniczego (1257); pamięć faz i Ω_eff w danych 787 to artefakt przyspieszenia hazardu (okno wypłaty, 1258–1259); faza przygotowania skupiona przy perycentrum, zostaje importem zasady III (1260) | — | wodór, p-Ps, o-Ps osobno | 1152, 1257, 1258, 1259, 1260 |
| próg trwałości prototypu a masy | **zamknięte**: U*_proto = (1 − 2μ/M)U*, ślepy test M₁ 3 (0,982 f U*); decyzja autora XRET = SRET (cała moc albo nic) | — | — | 1254, 1255 |
| siła prowadzenia U₀ | bez zmian: niewyprowadzona, warunkowa; linia nie zależy od U₀ w oknie | — | — | 1158, 1163 |

## C. Kryterium następnego etapu (prereg)

Pozycja w zakresie modelu, niezamknięta, dotykająca obserwabli z resztą > 1σ albo zadeklarowanego importu:

- silnik, w zakresie modelu: **brak** (od 1015);
- prototyp: jedyna obserwabla z resztą > 1σ to nadal linia 2P wodoru toru (+2,9σ; z QED silnika +1,3σ), tor zamknięty bramką w 1173; otwarte pozycje prototypu (rozrzut 1171, reguła spinu ruchomego źródła, HFS 2P₁/₂, τ 2p, U₀) linii nie zmieniają albo są warunkowe;
- zadeklarowane importy odłożone: tylko **mα⁷ Ps** (dotyka HFS 1S +5,17σ wobec Ritter, ν₀ −4,28σ, 1S–2S +1,43σ); #26 mionu zamknięty w 1253.

Wynik: w zakresie modelu **brak** pozycji spełniającej kryterium; następny krok to decyzja autora o imporcie mα⁷ Ps albo zamknięcie fazy.

## D. Artykul.md — rozbieżności z wątkiem 1261–1270 (poprawione w 1271)

| miejsce | było | poprawka | audyt źródłowy |
|---|---|---|---|
| streszczenie, zdanie o prototypie | odchyłki toru to „klasyczne wyrazy α⁶”; linie z importami QED 0,3–10,8σ od pomiarów (silnik 0,1–5,2σ) | odchyłki to dokładny Darwin dwóch ciał i skale 1/C²; z tymi samymi importami QED linie prototypu równe silnikowi do 0,06 MHz | 1263, 1266, 1267, 1270 |
| narracja 5.3, zdanie [1246] | reszta 1S „jest klasycznym członem α⁶ toru 1S spoza teorii Darwina” | dopisek: wniosek odwołany — błąd odczytu J [1263] | 1263 |
| narracja 5.3, zdanie [1251] | „pozostaje odczyt albo zachowawczy człon 1/c⁴” | dopisek: okazał się nim odczyt J [1263] | 1263 |
| narracja 5.3, zdanie [1256] | ekstrapolacja nie tłumaczy reszty | dopisek: reszta była błędem odczytu J [1263] | 1263 |
| wnioski, zdanie o prototypie | odchyłki maleją jak klasyczny wyraz α⁶ [1230, 1233, 1236] | dopisek: część bez spinu = dokładny Darwin dwóch ciał [1263]; z importami QED linie = silnik do 0,06 MHz [1267, 1270] | 1263, 1267, 1270 |
