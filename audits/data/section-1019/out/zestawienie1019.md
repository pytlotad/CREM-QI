# Audyt 1019: bilans importów prototypu pola lokalnego po 1017–1018

Źródła: paragrafy i wiersze tabel Model.md audytów 872–990, 1017, 1018 oraz `../section-991/out/zestawienie991.md`. Bez biegów, kod bez zmian.
Kryterium jest takie samo jak w 991. Wiersz ma postać „przyciąganie wyprowadzone, cel importem”, gdy dynamika przyciąga do wartości wpisanej.
„Liczby wpisane” to stałe podane z zewnątrz. Wejścia mierzone (α, masy, g, μ) się nie liczą, tak samo jak w liście importów silnika.

## Q1. Importy w najmniejszej postaci

| import | postać (gdzie wchodzi) | liczby wpisane | skąd | próba wyprowadzenia, błąd | kanały |
|---|---|---|---|---|---|
| cel blokady J (poziom n) | faza źródła ψ = S/ħ (∫p·dx z fazą spinu), domknięcie co 2π na obieg | 0 (reguła: faza = działanie / ħ) | zasada I | 871–872: przy zegarze lagranżjanu blokady przy 2k/3, nie przy n; o poziomach decyduje wybór fazy | wszystkie jednakowo |
| cel blokady L (połówka Maslowa) | zegar χ: poślizg π na okres radialny (od 1017; wcześniej skok −π/2 w każdym punkcie zwrotnym) | 1 (π) | Maslow (743, 748: wynika z równania pola) | 1018: przejęcie z retardowanego pola pamięci daje w najlepszym punkcie 0,004 rad, czyli L za duże o 6·10⁻⁴ ħ; bramka 10⁻³ rad niespełniona | wszystkie jednakowo |
| kwantowe ⟨1/r³⟩ stanów P | czynnik (l + ½)²/(l(l + 1)) na fazie Thomasa–BMT (957) i spin–spin (964, 965) | 1 (9/8 przy l = 1) | QM | 956: bez czynnika 0,885 / 0,890 pomiaru 2P₃/₂ − 2P₁/₂ (klasyczna średnia 8/9) | wodór F = 0 / F = 1, o-Ps |
| Darwin stanów S | skok fazy ψ −π/C² na perycentrum stanu S (wybór \|Lc\| < 1) | 1 (π/C², czyli ΔJ = α²/2) | wynik Darwina = import 17 silnika do 2·10⁻¹⁶ (988) | — | wodór Z / F = 0 / F = 1, Ps |
| kontakt nadsubtelny | skok −2π·ΔJ·⟨S₁·S₂⟩ na perycentrum stanu S, ΔJ = (2/3) g₁g₂μ²/(m₁m₂C²) | 3 (2/3; ⟨S₁·S₂⟩ +¼ dla F = 1, −¾ dla F = 0) | Fermi, algebra spinu QM | — | wodór F = 0 / F = 1, p-Ps / o-Ps |
| SPS: brak spin–orbity w stanie S | w stanie S faza Thomasa–BMT nie wchodzi do zegara ψ (955) | 0 (reguła) | QM (l = 0) | bez reguły kanał F różnił się od Z poza kontaktem (955) | wodór F = 0 / F = 1, o-Ps |
| wirtualna anihilacja | skok −2π·ΔJ_a·P_T, ΔJ_a = 2μ²/(m₁m₂C²), P_T = 1 tylko dla o-Ps | 1 (2) | QED | — | tylko o-Ps (p-Ps P_T = 0, wodór brak) |
| kąt modelu wektorowego | pochylenie spinu trypletu do L: cos θ = ½, −½, −1 dla J = 2, 1, 0 (965) | 3 | QM (\|L\|² = \|S\|² = 2, \|L + S\|² = J(J + 1)) | 964: rzuty na normalną dają tylko J = 2 | tylko o-Ps n = 2 |
| reguła Δl = ±1 | jawna symetria stanu s (981–984) | 0 (reguła) | QM | bez symetrii 2s / 2p 2,41 | wszystkie jednakowo |
| kształt stanu | mod (funkcja) | funkcja | zasada II | 990: przekrycie z modem 0,69 / 0,17 / 0,61 (1s / 2s / 2p) | wszystkie jednakowo |

Razem: **10 liczb**, **3 reguły** (faza = S/ħ, SPS, symetria stanu s), **1 funkcja** (kształt stanu).
Warunkowe, ale nie import: zarodek J_r ≥ ½ (warunek początkowy blokady L) i konstrukcja kopii pola (τ 2p, 0,34–2,27 × pomiaru).

## Q2. Spójność klasyfikacji 991 z jej własnym kryterium

| wiersz 991 | 991 | po 1019 | dlaczego |
|---|---|---|---|
| blokada L = l + ½, J_r = n_r + ½ | warunkowe | **przyciąganie wyprowadzone; cel importem (poślizg π na okres, 1017); zarodek J_r ≥ ½ warunkowy** | skok Maslowa był postacią wpisaną, czyli importem według kryterium 991 („także jako faza lub skok”); wiersz ma teraz tę samą postać co blokada J |
| nadsubtelna stanów S wodoru; 1S p-Ps / o-Ps; 1S–2S o-Ps | import (⟨S₁·S₂⟩, Fermi; anihilacja QED) | import bez zmiany statusu; **do treści dochodzi SPS** | reguła SPS (955) jest decyzją wpisaną, a w 991 jej nie wymieniono |
| pozostałe 13 wierszy | — | bez zmian | sprawdzone: wyprowadzone wiersze nie mają współczynnika policzonego ze znanego wyniku; warunkowe τ 2p zależy od konstrukcji kopii |

## Q3. Odpowiedniki w liście importów silnika

| import prototypu | silnik |
|---|---|
| cel blokady J | zasada I (reguła Q: całkowite działanie w ħ); bez osobnego numeru |
| połówka Maslowa (SLIP = π) | #6 start Langera L = (l + ½)ħ (część #5) |
| ⟨1/r³⟩ × 9/8 | #18: Breit–Pauli przez reguły Q i B, wartości oczekiwane QM |
| Darwin stanów S | #17, przy l = 0 zastąpiony przez #21 (988: ta sama liczba) |
| kontakt nadsubtelny, ⟨S₁·S₂⟩ | #10 (kontakt Fermiego jako granica l → 0 reguły B), #7 (singlet / tryplet) |
| SPS | brak bezpośredniego odpowiednika |
| wirtualna anihilacja | #16 |
| kąt modelu wektorowego | #18 (przez regułę B) |
| reguła Δl | #3 (zawarty w #2 i siatce) |
| kształt stanu | zasada II |

Wniosek: prototyp nie dodaje do silnika żadnego importu. Ma dwa elementy, których silnik nie ma jako osobnej pozycji: SPS (w silniku wynika z reguł dla l = 0) i cel 2πn (w silniku jest zasadą I, a nie numerowanym importem). Każdy pozostały import prototypu ma w silniku numerowany odpowiednik o tej samej treści.
