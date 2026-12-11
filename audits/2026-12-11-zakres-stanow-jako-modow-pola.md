# Zakres prototypu dynamicznego — stany jako mody pola na polu lokalnym (szkic)

**Przyjęty przez autora 2026-12-11** (szkic z 2026-12-11 po audycie 989; decyzja „Zróbmy 1”: przyjąć i zrobić M0). Etapy oznaczone są literą M. Pierwszy etap M0: audyt 990. **Zamknięty po M0 (990), zgodnie z decyzją (a).**

Kontynuuje `audits/2026-11-30-zakres-prototypu-pola-lokalnego.md`, którego etapy L0–L8 są zamknięte (d⁹, d¹⁰). Wątek stanów,
który L7 przekazał dalej, nie ma tam etapu. Dokument quasi-3D (`audits/2026-11-26-zakres-prototypu-quasi-3d.md`) też go nie przejmuje,
bo jest zastąpiony.

## Cel

Kształt stanu ma wynikać z dynamiki pola, tak żeby z jednego obiektu wynikały naraz:
- poziom energii;
- reguła wyboru Δl = ±1;
- tempo przejścia.

Każdy kanał liczymy osobno: wodór F = 0 i F = 1, p-Ps i o-Ps. Porównujemy z pomiarami z cytowaniem. Wyjątkiem są tempa E1 wodoru,
dla których odniesieniem jest dokładne tempo QM.

Prototyp zostaje offline, a silnik pozostaje nietknięty aż do etapu decyzji o produkcji.

---

## 1. Punkt wyjścia

### 1.1. Co przekazał L7 (981–984, 989)

Czas życia 2p wodoru zależy od konstrukcji kopii pola przy tej samej dynamice. W siedmiu wariantach wynosi od 0,34 do 2,27 pomiaru
1,600 ns (Bickel i Goodman, Phys. Rev. 148, 1 (1966)). Najprostszy wariant daje 0,94 statycznie i 0,92 z zejścia. Konstrukcja stanu musi więc
mieć cztery własności:

1. **Harmonika kątowa równa l, a nie n.** Przy fazie pełnego działania 2s → 1s jest 2,3 razy silniejsze niż 2p → 1s (978).
2. **Symetria amplitudy stanu s.** Pojedyncza elipsa jej nie ma, a precesja apsyd (~5·10⁵ j.a. dla 2s) jest ~500 razy wolniejsza
   niż pamięć pola. Przy mniejszym C blokady L1 się rozpadają (próba w 982).
3. **Profil amplitudy**, od którego zależy |d₁₂|. Sama fala radialna z węzłami go nie poprawia (984).
4. **Jedna reguła dla wszystkich stanów.** Symetryzacja tylko stanów s daje 0,87 pomiaru, a wszystkich stanów 2,27 (982).

### 1.2. Konstrukcja rekomendowana w 989

Stan jako mod pola (prototyp prowadzenia, 743–784):

| wynik | audyty |
|---|---|
| widmo pola ruchu względnego daje fazę Maslowa J_r = n_r + ½ i długość Langera L = l + ½ (różnice skończone, do 4·10⁻⁸) | 743, 748 |
| reguła Δm = ±1 z całek kątowych modów; tempo Fermiego 1,0000 w kodzie | 782 |
| zejście (0,1) → (0,0) z tempem 0,998 Γ_Fermi przy stałej normie pola; kaskada (0,2) → (0,1) → (0,0) z \|Δm\| = 1 | 784 |
| **przeczy:** bez ziarna stany wzbudzone nie promieniują (782); przy szerokościach kaskada jest odwrócona (783); przy stałej normie znika wybór torusa, a (2,0) nie zanika (784); start logistyczny z opóźnieniem ~16 czasów życia (784) | 782–784 |

Pole lokalne (L0–L7) daje:
- blokady J, J_r i L;
- poziomy z relatywistyką (Sommerfeld);
- ciemność stanów zablokowanych;
- przejście z bilansem energii;
- zejście, które nadąża za tempem z kopii (985).

### 1.3. Ryzyko zasadnicze

Baza modów to ten sam obiekt, który silnik importuje jako fale EBK (zasada II). Etap ma wartość tylko wtedy, gdy mody wynikają
z dynamiki pola modelu. Jeśli trzeba je wpisać, odtworzymy import silnika w innej postaci (lekcja 988).

## 2. Etapy

Każdy etap to osobny audyt (lub seria) z preregiem i bramką. Następny etap rusza dopiero po przejściu poprzedniego.

| etap | co dodaje | bramka |
|---|---|---|
| **M0** źródło modów | rozstrzygnięcie ryzyka 1.3: czy stacjonarna kopia zablokowanej orbity pola lokalnego (L0–L7) jest modem równania pola z 743 / 748; przegląd 743–760 i pomiar rzutu kopii na mody | (i) przegląd: równanie pola i jego widmo wyprowadzone, a nie wpisane — zapis w preregu, decyzja autora; (ii) rzut stacjonarnej kopii stanu (n, l) na mody: udział modu o tych samych (n_r, l) ≥ 0,9 w 1s, 2s, 2p (wodór F = 0 / F = 1, p-Ps / o-Ps) |
| **M1** mody 3D | mody radialne 3D z (l + ½)² (Langer) dla n ≤ 3; płaszczyzna orbity z L2 (961) | poziomy = Bohr do 10⁻⁶; zgodność z blokadami pola lokalnego (J z L1, energia z L3) do 10⁻⁴; RAM ≤ 4 GB na proces |
| **M2** przejście z dipola modów | tempo z dipola pola między modami M1, bez kopii | wodór 2p → 1s: τ = 1,600 ns (Bickel i Goodman 1966) co do rzędu, potem 10 %; 2s → 1s z całek kątowych ≤ 10⁻³ tempa 2p; Ps raport wobec 3,19 ns (QM, pomiaru brak) |
| **M3** zejście dynamiczne | orbita pola lokalnego schodzi z tempem M2 (moment siły zachowujący J_r jak w 971); start bez opóźnienia logistycznego | zanik wykładniczy od t = 0 (KS p > 0,05 na rozkładzie chwil zejścia); τ jak w M2 do 10 %; bilans: foton = \|ΔE\| do 10⁻⁶ |
| **M4** kaskada | stany n = 3; rozgałęzienia | 3p → 1s / 2s i 3d → 2p z tempami dokładnymi QM (tempa E1 wodoru, wyjątek) do 10 %; czas życia 3p 5,27 ns (QM) do 10 %; brak odwrócenia kaskady (783) |
| **M5** decyzja o produkcji | co przenieść do silnika, z wyłącznikiem | reguły 848 (bajt w bajt, walidacja 72/72); kryterium 987 (zastępuje import, nie gorsze od silnika o więcej niż rząd) |

## 3. Decyzje

- **(a)** M0 rozstrzyga sens całego planu. Jeśli wyjdzie, że mody trzeba wpisać, plan zamykamy po M0 i zapisujemy to jako wynik.
- **(b)** Bramki M2–M4 dotyczą wodoru, a pozytonium jest w raporcie (dla 2P Ps brak pomiaru czasu życia).
- **(c)** Wybór torusa (784: znika przy stałej normie) nie jest bramką M. Blokady daje pole lokalne, a mody służą tylko do opisu stanu
  i przejścia. Do sprawdzenia w M1, czy to połączenie jest spójne.
- **(d)** Prototyp zostaje offline (`audits/data/section-NNN`), a silnik dopiero w M5.

## 4. Ryzyka

- **Odtworzenie importu.** Mody wpisane z zewnątrz dadzą τ i Δl jak w QM, ale tylko jako inna postać zasady II (1.3; 988).
- **Wybór torusa a zanik (784).** Wybór przez tłumienie wymaga tłumienia szybszego niż zanik, a zanik promienisty jest wolniejszy.
  Pole lokalne może tę sprzeczność obejść, bo blokuje bez tłumienia modów. Do sprawdzenia w M1–M3.
- **Koszt 3D.** Komputer ma 7,8 GB RAM: jeden stan to jeden proces z `ulimit`.
- **Pozytonium.** W L6 do bramek wchodziły importy QED. W M2–M4 Ps zostaje w raporcie.

## 5. Dziennik etapów

| etap | audyt | wynik |
|---|---|---|
| (przegląd) | 989 | rekomendacja: stan jako mod pola (781–784) + pole lokalne; szkic zakresu do przyjęcia przez autora |
| M0 | 990 | **niezaliczony — plan zamknięty (decyzja (a))**: (i) NIE — równanie pola 743 przyjęte (postać równoważna Schrödingerowi), nie wyprowadzone; (ii) NIE — U kopii pola lokalnego z modem ψ_{n,l,m=l}: 0,69 / 0,17 / 0,61 (1s / 2s / 2p, faza lθ + fala radialna, wszystkie kanały), po jawnej symetrii 0,75 / 0,81 / 0,95; faza działania 0,48 / 0,11 / 0,09; stan nie wynika z dynamiki pola lokalnego, zasada II zostaje importem |
| (bilans) | 991 | zestawienie całej drogi pola lokalnego (871–990) z M0: kształt stanu w kolumnie importów |
