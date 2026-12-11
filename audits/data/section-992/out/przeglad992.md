# Audyt 992 — otwarte wątki silnika produkcyjnego (przegląd, bez biegów)

Źródła: log `audits/2026-09-10-para-ortho-after-dipole-fix.txt` (DALEJ 790–869), Model.md sekcje 9 i 10, wpis 734.
Od 867 kod silnika nie był zmieniany (868–991: prototypy offline albo audyty bez zmiany kodu).

**Sprostowanie kandydata 991.** Kandydat 1 z 991 nazwał dryf okna wypłaty (849–850) i ZDC w produkcji (848) otwartymi. Oba są zamknięte:
dryf okna w 851–852 (stabilny przyrost fotonu domyślny, rms Δn 4 → 3 wodoru 54 → 1,2 µeV, reszta składnikiem ε² dynamiki), ZDC w produkcji
w 853–854 (siła produkcji ma postać O, klasa B; czas życia o-Ps zmienia się o −0,0044 %, p-Ps bajt w bajt).

## Q1. Wątki

| wątek | status | audyty |
|---|---|---|
| dryf okna wypłaty | zamknięty | 849–852 |
| ZDC w produkcji | zamknięty (tylko spójność) | 848, 853–854 |
| −7,7 % udziału opóźnienia o-Ps | zamknięty (artefakt delty addytywnej) | 846, 862 |
| postać O domyślna w pomiarze p814, start Tulczyjewa | zamknięte (pierwszy rząd wystarcza, szum ~0,0002 MHz) | 863–865 |
| pomiar zapadania przy n > 1, wzór Petersa | zamknięte (domyślne 856, 857, 861) | 855–861 |
| tempo E1 stanów s przy n ≥ 7 (punkt (a) sekcji 10) | zamknięty (tempo E1 z fali EBK, ~1 % QM) | 734 |
| **nieparzysty człon postaci Tulczyjewa** (−0,0895 MHz) | **otwarty** — DALEJ 866d (b) / 867d niewykonane | 866, 867 |
| część parzysta Thomasa w postaci O (wodór +0,063 MHz) | otwarty (ten sam łańcuch co wyżej) | 838, 865d |
| szum postaci O w Ps przy dużym mimośrodzie | otwarty (poniżej niepewności ν₀ ~3000 ×) | 865 |
| p-Ps / o-Ps przy zapadaniu n = 1: 0,997 / 1,047 wzoru Petersa; reszta 0,5 % przy n = 2 | otwarty (kontrola integratora, bez pomiaru) | 856d, 860d, 861b |
| wspólny blok mα⁶ poziomów n = 2 Ps | otwarty — wymaga importu QED (rodzina #24) | 820c |
| QED wodoru α(Zα)⁶, HFS Ps poza jedną pętlą | otwarte — import QED | 620, 721, 810 |
| wychwyt (eksp. 5) | bez pomiaru w repozytorium | 553, 579 |
| koszt transportu spinów w stanach s | wydajność, bez obserwabli | 381, 385, 388 |

## Q2. Obserwable produkcji wobec pomiaru

| obserwabla | reszta | σ | przyczyna wg tabeli |
|---|---|---|---|
| τ p-Ps | 125,161 wobec 125,14(3) ps | +0,7 | — |
| τ o-Ps | 142,046 wobec 142,037(26) ns (Vallery i in. 2003) | +0,35 | — |
| HFS 1s Ps (p-Ps / o-Ps) | 203,381 GHz wobec 203,3942(16) GHz (Ishida i in. 2014) / 203,38910(74) GHz (Ritter i in. 1984) | −8 / −11 | QED poza jedną pętlą (import) |
| 1S–2S o-Ps | +11,68 MHz wobec 1 233 607 216,4(3,2) MHz (Fee i in. 1993) | +3,7 | brakujące QED α⁶ (Karshenboim 2004) |
| ν₀ Ps | −4,90 MHz wobec 18 501,02(61) MHz (Gurung i in. 2020) | −8,0 | blok mα⁶ + napięcie QED–pomiar |
| ν₂ Ps | −2,68 MHz wobec 8 627,94(95) MHz (Sheldon i in. 2023) | −2,8 | blok mα⁶ |
| 2P₃/₂ − 2P₁/₂ wodoru (F = 0 = F = 1) | −0,025 MHz wobec 10 969,045(15) MHz | −1,7 (+0,99 z niepewnością QED) | — |
| Lamb wodoru 2S₁/₂ − 2P₁/₂ / 2P₃/₂ − 2S₁/₂ | +0,46 / −0,79 MHz wobec 1 057,8298(32) / 9 911,200(12) MHz | +144 / −66 | pominięte α(Zα)⁶ |
| 1S–2S wodoru | −3,16 MHz (1,3·10⁻⁹) wobec Parthey i in. 2011 | ≫ 1 | pominięte α(Zα)⁶ |
| HFS 2P₁/₂ wodoru | 59,169 wobec 59,22(14) MHz | −0,37 | — |
| τ 2p wodoru | 1,59572 wobec 1,600(4) ns | −1,1 | (QM 1,596 — odniesienie) |

Wodór F = 0 i F = 1 tabela sekcji 9 rozróżnia tylko w liniach Lymana-α i rozgałęzieniu F′; reszty wyżej są wspólne. p-Ps / o-Ps — osobne
wiersze dla czasów życia; linie n = 2 i 1S–2S dotyczą o-Ps.

Wszystkie reszty produkcji > 1σ pochodzą z QED wyższych rzędów, których model nie ma (poza #11, #24, #25).

## Q3. Otwarte wątki w zakresie modelu

| wątek | zakres | następny krok | koszt | obserwabla produkcji |
|---|---|---|---|---|
| nieparzysty człon Tulczyjewa | klasyczna dynamika (postać Thomasa w 1/c⁴) | wyprowadzić analitycznie brakujący człon (866d (b)); porównać z −0,0895 MHz | bez biegów, potem przełącznik pomiarowy | nie (ścieżka pomiarowa p814); pośrednio 2P wodoru: F = 0 +5,3σ, F = 1 −6,9σ w tempie apsyd (867) |
| część parzysta Thomasa (+0,063 MHz) | klasyczna + porządek kwantowy (842) | z tym samym rachunkiem | jak wyżej | nie |
| szum postaci O w Ps | numeryka | niezdefiniowany | biegi | nie |
| p-Ps / o-Ps przy zapadaniu n = 1 | klasyczna dynamika | rozrzut ziaren (860d) | biegi | nie (kontrola integratora, brak pomiaru) |

## Rekomendacja (wg kryterium preregu)

W zakresie modelu nie ma otwartego wątku dotykającego obserwabli produkcji z resztą > 1σ. Największa reszta wobec pomiaru (pośrednio,
przez most Diraca 866) należy do wątku **nieparzystego członu postaci Tulczyjewa**: ścieżka pomiarowa p814 w postaci O odbiega od Diraca o
+5,3σ (F = 0) / −6,9σ (F = 1) przedziału 2P, a produkcja (2P z energii Sommerfelda, +0,99σ) jest bez zmian. Następny krok: rachunek
analityczny rozwinięcia 1/c⁴ postaci Tulczyjewa (bez biegów).

Do autora, bez rekomendacji: import bloku mα⁶ Ps n = 2 i α⁶ 1S–2S (ν₀ −8σ, ν₂ −2,8σ, 1S–2S +3,7σ; zostawiłby napięcie QED–pomiar ν₀ ~4,5σ),
HFS Ps poza jedną pętlą (−8σ / −11σ), α(Zα)⁶ wodoru.
