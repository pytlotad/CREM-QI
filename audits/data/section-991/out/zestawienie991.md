# Audyt 991 — bilans drogi pola lokalnego (871–990)

Źródła: dziennik i decyzje `audits/2026-11-30-zakres-prototypu-pola-lokalnego.md`, dziennik `audits/2026-12-11-zakres-stanow-jako-modow-pola.md`,
preregi i UZUPEŁNIENIA audytów wymienionych w tabeli. Bez biegów. Klasyfikacja wg kryterium preregu 991:
- **wyprowadzone** — z równań ruchu i pola, żaden współczynnik nie policzony ze znanego wyniku;
- **warunkowe** — wyprowadzone, ale zależne od wyboru konstrukcji albo warunku początkowego, którego dynamika nie narzuca;
- **import** — współczynnik, kąt, średnia kwantowa albo postać wpisane decyzją autora, także w postaci fazy lub skoku.

## Q1. Wielkości

| wielkość | status | liczba | audyty |
|---|---|---|---|
| blokada J (poziom n) | **wyprowadzone** przyciąganie (od góry i od dołu, n = 1, 2, 3); **import** cel 2πn na obieg (zegar S3) | J − n ≤ 2,4·10⁻⁵; wodór F = 0 / F = 1, p-Ps / o-Ps jednakowo | 872, 879, 880, 949 |
| energia poziomu = Bohr(J), niezależnie od L | **wyprowadzone** | do 4,6·10⁻⁶ w każdym kanale | 954 |
| blokada L = l + ½, J_r = n_r + ½ | **warunkowe**: zegar χ z wpisanym skokiem Maslowa −π/2 w punktach zwrotnych; zarodek J_r ≥ ½ jako warunek początkowy | 11 / 12 startów w każdym kanale (wodór F = 0 / F = 1, p-Ps / o-Ps) | 897–954 |
| relatywistyka (Sommerfeld) | **wyprowadzone** (wodór) | energia (1, ½) 0,9996–0,9998, (2, ½) 0,9983–0,9985; precesja apsyd 1,0007–1,0012 (F = 0 / F = 1); Ps raport: energia 0,98 / 0,86, precesja 0,998 / 0,986 | 906–945 |
| precesja spinu i płaszczyzny (BMT, quasi-3D) | **wyprowadzone** | = Ω_A do 6,6·10⁻⁴ (wodór i Ps, n = 1, 2) | 904, 959–961 |
| ciemność stanu zablokowanego | **wyprowadzone** | R = (ΓT/π)² | 876, 877 |
| 2P₃/₂ − 2P₁/₂ wodoru | **wyprowadzone** znak i rząd (faza Thomasa–BMT); **import** ⟨1/r³⟩ kwantowe (× 9/8) | stopień 1: F = 0 / F = 1 0,885 / 0,890 pomiaru; z importem 10 925,47 / 10 992,65 MHz, średnia 10 959,06 MHz = 2,73557·10⁷ nm = 4,5323·10⁻⁵ eV (45,323 µeV), −9,1·10⁻⁴ od 10 969,045(15) MHz (Hagley i Pipkin, PRL 72, 1172 (1994)) | 956–958 |
| Darwin stanów S | **import** w postaci fazy: skok −π/C² policzony z wyniku Darwina, energia = import 17 silnika (do 2·10⁻¹⁶) | 1S 175 085 MHz = 1,71227·10⁶ nm = 7,24093·10⁻⁴ eV, 2S 21 902 MHz = 1,36879·10⁷ nm = 9,05794·10⁻⁵ eV; linia 1S–2S 4–5·10⁻⁹ od Parthey i in., PRL 107, 203001 (2011) | 946, 947, 988 |
| nadsubtelna stanów S wodoru | **import** (⟨S₁·S₂⟩, współczynnik Fermiego) | 1S 1 420,637 MHz = 2,11027·10⁸ nm = 5,87528·10⁻⁶ eV, +1,6·10⁻⁴ od Hellwig i in. (1970); 2S 177,238 MHz = 1,69147·10⁹ nm = 7,32997·10⁻⁷ eV, −1,8·10⁻³ od Kolachevsky i in. (2009); linia 1S–2S F = 1 − F = 0 −1 243,40 MHz wobec −1 242,85 MHz | 955 |
| 1S p-Ps / o-Ps | **import** (kontakt jak wyżej + współczynnik anihilacji QED) | 203 058,49 MHz = 1,47638·10⁶ nm = 8,39782·10⁻⁴ eV, −1,6·10⁻³ od Ritter i in., PRA 30, 1331 (1984) | 955, 962 |
| Ps n = 2: ν₀, ν₂ | **import** (kąt modelu wektorowego, 9/8) | ν₀ 17 885,67 MHz = 1,67616·10⁷ nm = 7,39692·10⁻⁵ eV = 0,967 Gurung i in. (2020); ν₂ 11 219,45 MHz = 2,67208·10⁷ nm = 4,63999·10⁻⁵ eV = 1,30 Sheldon i in. (2023) | 964, 965 |
| 1S–2S o-Ps | **import** (część spinowa jak wyżej) | 1 233 608 123,33 MHz = 243,020820 nm = 5,10179327 eV, +7,35·10⁻⁷ od Fee i in., PRL 70, 1397 (1993) | 963 (d⁷) |
| przejście 2 → 1: częstość i bilans | **wyprowadzone** (dudnienie kopii pola) | częstość = E₂ − E₁ do 10⁻⁵; foton = \|ΔE\| do 2·10⁻⁵, praca 0,25 %; szerokość linii niesprawdzona | 882–888, 971–980 |
| skalowanie tempa | **wyprowadzone** tylko w C | ∝ (ω³\|d₁₂\|²/C³)^1,07 (wodór F = 0) / ^1,02 (o-Ps) | 973 |
| τ 2p wodoru, τ 2P Ps | **warunkowe**: konstrukcja kopii (siedem wariantów 0,34–2,27 × pomiaru) i moc Crispa–Jaynesa jako moment siły | wodór 1,502 ns = 0,94 × 1,600(4) ns (Bickel i Goodman, Phys. Rev. 148, 1 (1966)) statycznie, 0,92 × z zejścia; F = 1 / F = 0 1,000; Ps 0,94 × 3,19 ns (QM, pomiaru brak), o-Ps / p-Ps 0,996 | 975–985 |
| reguła Δl = ±1 | **import** (tylko z jawnej symetrii stanu s) | 2s / 2p 2,41 bez symetrii, 10⁻⁸ z symetrią | 981–984 |
| kształt stanu (mod) | **nie z dynamiki** — zasada II importem | U z modem 0,69 / 0,17 / 0,61 (1s / 2s / 2p, każdy kanał); po symetrii 0,75 / 0,81 / 0,95 | 990 |

## Q2. Błędy usunięte po drodze

| błąd | gdzie wykryty |
|---|---|
| reszta energii elips MODE 1 — błąd odczytu energii (znak Darwina, działanie kanoniczne) | 892–894 |
| odchyłka stanów L = ½ (−8,7 / −11,1 µeV) — opóźnienie odczytu energii, nie dynamika | 914–915 |
| −0,13 p w zegarze ψ — rachunek kroku (~H³) | 928 |
| „błąd kroku Ps rzędu 1” — asymptotycznie rząd 2; rząd 1 z 930–938 wycofany | 939 |
| ramię Darwina puste z konstrukcji (błąd preregu) | 942 |
| siła spin–orbita w płaszczyźnie liczyła energię drugi raz obok fazy BMT | 960 → 961 |
| definicja linii przez D = E + μ/2J², ślepa na przesunięcia przez J | 963 |
| przypis ν₁: Hagena i in. (1993) mierzyli ν₂ | 966 |
| τ 2p 1,66 ns (969) — artefakt orientacji zarodka | 970 |
| praca oporu 40 % (971) — artefakt licznika przy LL 1 | 972 |
| faza zapisu kopii e^{i(φ+Et)} (znosi się dla n = 1) | 974 → 975 |
| niemonotoniczność M(q), Ps / wodór 4,53 i τ 1,29 × — artefakty siatki kopii | 977–978 |
| czynnik 1,1 zejścia — brak fazy progu w referencji, nie fizyka | 985 |
| L5a jako kandydat do przeniesienia — współczynnik z wyniku Darwina | 988 (sprostowanie 987) |

## Q3. Co to mówi o zasadach silnika

- **Zasada I (wartości):** pole lokalne czyni blokady atraktorami, ale cel 2πn i skok Maslowa −π/2 są wpisane w zegary — ta sama treść co import silnika (całkowitość J/h, skok w punkcie zwrotnym), w postaci dynamicznej.
- **Zasada II (elementy macierzowe):** kształt stanu, reguła Δl i tempo bez wyboru konstrukcji nie wynikają z dynamiki (981–984, 990) — import bez zmian.
- **Zasada III (prawdopodobieństwa):** nie badana na polu lokalnym (zejście deterministyczne z progu RR 6).
- **Zasada IV (punkt r = 0):** kontakt Darwina, Fermiego i anihilacja mają postać skoku fazy przy perycentrum, ale współczynniki są wpisane; Darwin = import 17 algebraicznie (988).
- **Wkład własny prototypu:** relatywistyka i precesja BMT w fazie, ciemność stanu zablokowanego, przejście z częstością E₂ − E₁ i bilansem z dudnienia pola — wszystko poza kształtem stanu i współczynnikami kontaktowymi. Silnik ma te wielkości dokładniej z reguł I–IV, więc nic nie przenosimy (d¹⁰).
