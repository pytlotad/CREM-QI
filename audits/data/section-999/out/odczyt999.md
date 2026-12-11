# Audyt 999 — jak silnik liczy energię fotonu pary (odczyt kodu, bez biegów)

Drzewo 667662ad. Bez biegów: wynik wynika wprost z kodu, więc biegi kontrolne nic by nie dodały.

## Q1. Gałęzie energii fotonu

| ścieżka | warunek | energia fotonu | wiersz |
|---|---|---|---|
| sekularna (`quantumFor`) | para związana, n ≥ 2, reguła działania (domyślna od 352) | E(n) − E(n − Δn) = B(1/n′² − 1/n²), Δn = min(k, ⌊n − 1⌋) | crem_collapse.hpp:7729–7760; crem_trajectory.hpp:626, 710, 790 |
| sekularna | n < 2 (brak szczebla poniżej; zapadanie poniżej stanu podstawowego) | ħω_orb × k (chwilowa) | crem_collapse.hpp:7762 (gBohrLevelPhotonEnergy domyślnie fałsz, configuration_panel.hpp:378) |
| sekularna | para niezwiązana (E ≥ 0) | ħω_orb × k | crem_collapse.hpp:7615–7616 |
| sekularna | `CREM_PHOTON_FROM_SPIN` (jawny) | ħ·ω spinu | crem_collapse.hpp:7703–7724 |
| mechaniczna (`actionRulePhotonEnergy`) | para związana, szczebel poniżej | E(n) − E(n′) − gap²/(2W) (odrzut); od 826 n′ = całkowity szczebel | crem_trajectory.hpp:811–850, 2635, 2693–2698 |
| mechaniczna | brak szczebla poniżej | foton odmówiony | crem_trajectory.hpp:845–846, 2694–2696 |
| mechaniczna | para niezwiązana, ħω(r) > E_kin (wychwyt) | E_kin + B/n² − (…)²/(2W), n = round(√(B/(ħω(r) − E_kin))) (Kramers: ħω(r) tylko wybiera poziom) | crem_trajectory.hpp:2595–2633 |
| mechaniczna | para niezwiązana, ħω(r) ≤ E_kin (bez wychwytu) | ħω(r) lokalne | crem_trajectory.hpp:2606–2610 (warunek), wartość z hazardu |
| obie | `CREM_NO_ACTION_PHOTON` (jawny) | k ħω_orb | crem_trajectory.hpp:626 |

Kanały p-Ps / o-Ps i wodór F = 0 / F = 1 przechodzą przez te same funkcje. Część spinowa i poprawki szczebla są dodawane przez wywołujących
(`pairEigenGapShift`, `gapShift`, `photonSpinEnergyJump`: crem_collapse.hpp:9408, 9480, 9534); nie sprawdzano ich tu liczbowo.

## Q2. Sprostowanie 997 / 998

Raport 997, Model.md, README.md i log 998 mówiły, że tryb `--radiation-reaction stochastic` liczy foton z chwilowej ω_orb. Dla stanów
związanych n ≥ 2 to nieprawda: od audytu 352 domyślna reguła działania daje różnicę poziomów E(n) − E(n′). To jest wariant A z 998,
czyli średnia ω po kroku działania. Źródłem błędu był opis README (około wiersza 2782), który przedstawia stan sprzed 352.

Chwilowe ħω zostaje tylko tam, gdzie poniżej nie ma szczebla:
- przy n < 2, czyli poniżej stanu podstawowego, w domenie zapadania;
- w parze niezwiązanej bez wychwytu, czyli w odpowiedniku promieniowania hamowania.

Przy wychwycie ħω(r) tylko wskazuje poziom końcowy, a energię fotonu daje bilans.

## Wniosek

Wynik 998 potwierdza regułę, którą silnik już stosuje (352 dla ścieżki sekularnej, 398 dla mechanicznej, 826 z celem w całym szczeblu).
Nie wskazuje błędu silnika. Jedyną gałęzią z częstością chwilową w domenie, gdzie istnieje pomiar, jest foton swobodno-swobodny pary
niezwiązanej. To jest kandydat „promieniowanie hamowania” z 998.
