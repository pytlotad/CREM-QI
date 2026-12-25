# Kwantowanie przez atraktory samozapisanego pola w atomie Coulomba dwóch ciał ze spinem

*Szkic (audyt 1332; rysunki audyt 1333, `figures/prototyp/`). Wszystkie liczby pochodzą z audytów projektu CREM-QI; numery w nawiasach [NNN] odsyłają do
`audits/2026-09-10-para-ortho-after-dipole-fix.txt` i `audits/data/section-NNN/`. Program prototypu jest offline
(`audits/data/section-878/local878.cpp` dla basenów i wychwytu oraz `audits/data/section-NNN/local9xx.cpp`–`local13xx.cpp`); silnik modelu (`Model.md`, `Artykul.md`) nie jest tu używany.*

---

## Streszczenie

Badamy klasyczny model atomu wodoru i pozytonium, w którym orbita względna dwóch ciał zapisuje swoją fazę działania
w polu o skończonej pamięci, a to pole prowadzi orbitę. Dynamika jest relatywistyczna, z retardacją, z momentami
magnetycznymi i precesją BMT obu cząstek. Poziomy $J=n$ są w tym układzie **atraktorami**: orbita startująca między
poziomami dryfuje ku najbliższemu, trzyma blokadę z dokładnością $J-n\le2{,}4\cdot10^{-5}$, a energia równa się
energii Bohra przy danym $J$ do $4{,}6\cdot10^{-6}$, niezależnie od momentu pędu. Z tej samej dynamiki wynikają
relatywistyka Sommerfelda z odrzutem, dokładny człon Darwina dwóch ciał, precesja BMT, częstość i bilans energii
przejścia $2\to1$, a blokada $n=1$ przeżywa skok fotonowy w polu pozostawionym przez stan $2P$ bez żadnego zatrzasku.
Skala kwantowania nie wynika z dynamiki: cel $2\pi n$, połówka Maslowa i współczynniki kontaktowe są wpisane. Wobec
znanych prac o fali pilotującej — kroplach chodzących po drgającej cieczy, które mają samozapisane pole z orbitami
skwantowanymi tylko w układach dwuwymiarowych, i relatywistycznego analogu atomu Bohra z polem zadanym — połączenie
atraktorów samozapisanego pola z atomem Coulomba dwóch ciał, spinem, retardacją i porównaniem z pomiarami jest nowe.

---

## 1. Wstęp

Kropla odbijająca się od drgającej cieczy prowadzi się falą, którą sama zostawia, i w polu sił zewnętrznych ląduje na
orbitach o skwantowanym promieniu i momencie pędu: w układzie obracającym się [Fort i in. 2010], w potencjale
harmonicznym [Perrard i in. 2014], a w modelu stroboskopowym tworzy zbiór wielu współistniejących atraktorów
[López, Valani 2024]. Najbliżej atomu leży numeryczna kropla w dwuwymiarowej sile $1/r$ od naładowanej linii
[Tambasco i in. 2016]: orbity kołowe są skwantowane i przechodzą w chaos przez podwajanie okresu, ale bez poziomów
Bohra. Z drugiej strony relatywistyczny analog atomu Bohra w polu Coulomba w trzech wymiarach [Jamet, Drezet 2021]
odtwarza wzór Bohra–Sommerfelda, lecz pole jest tam odsprzężone od źródła, a kwantowanie wynika z ciągłości fali —
stabilność i przejścia zostały otwarte. Przegląd literatury [1331] nie znalazł pracy, która łączy oba elementy.

Pokazujemy, że w atomie Coulomba dwóch ciał pole zapisywane przez samą orbitę daje poziomy jako atraktory dynamiki, i
mierzymy, jak daleko ta dynamika sięga ilościowo: do relatywistyki, odrzutu, spinu, przejść i skoku fotonowego.
Równie ważne jest to, czego nie daje — skali kwantowania — i to mówimy wprost.

---

## 2. Model

**Dynamika.** Dwie cząstki punktowe o masach $m_1$, $m_2$ i ładunkach przeciwnych oddziałują retardowanymi polami
Liénarda–Wiecherta; każda ma moment magnetyczny o długości ze zmierzonego $g$ i spin precesujący według BMT. Promieniowanie
ciągłe jest kompensowane w sposób jawny (przełącznik SRET), więc orbita nie kolapsuje [1116, 1255].

**Pole pamięci.** Ruch względny zapisuje w przestrzeni konfiguracyjnej $\mathbf r=\mathbf x_2-\mathbf x_1$ dwa pola
zespolone: $\psi$ z fazą działania $\oint\mathbf p\cdot d\mathbf x$ i $\chi$ z fazą zegara radialnego. Źródło ma
szerokość $W=a_0/(2\mu)$, a pamięć tłumienie $\Gamma=1/(2\tau)$ [1156, 1157]. Pole żyje w przestrzeni konfiguracyjnej,
nie fizycznej: pola w przestrzeni fizycznej z fazą każdej cząstki osobno dzielą działanie w proporcji $m_j/M$ i
dają wodór o $J=n\cdot1{,}000544617$ i pozytonium bez stanu $n=1$, wbrew pomiarom [1170].

**Prowadzenie.** Orbita odczuwa potencjał $V=U_0\cos(\arg\psi-\varphi)$, gdzie $\varphi$ to faza zegara cząstki
(postać P, tor 1116). Siła nie zależy od amplitudy pola, tylko od fazy, a wynik nie zależy od $U_0$ w oknie
$[10^{-8};10^{-6}]$ Ha [1158, 1163].

---

## 3. Wyniki

### 3.1. Poziomy jako atraktory

Blokada $J=n$ trzyma się z dokładnością $J-n\le2{,}4\cdot10^{-5}$ we wszystkich kanałach — wodór $F=0$ i $F=1$,
pozytonium p-Ps i o-Ps [949, 1055, 1056]. Start z $J$ między poziomami dryfuje ku najbliższemu; granica basenów
między $n=1$ i $n=2$ leży przy $J_b\approx1{,}542$, dla wodoru i Ps jednakowo [1273, 1274]. Od dołu poziom $n=1$
przyciąga od ~0,38 w górę, a wychwyt $0{,}95\to1$ trwa $3{,}84\cdot10^5$ j.a. w wodorze i $1{,}93\cdot10^5$ j.a. w Ps,
zgodnie z prostym modelem pierścienia [1275]. Baseny i wychwyt mierzono programem local878 (MODE 0, linia
blokady Bohra, $C=137$), nie torem 1116; tempo dryfu w funkcji startu pokazuje rys. 1, a przebieg wychwytu rys. 2
[1333]. Energia równa się energii Bohra przy danym $J$ do $4{,}6\cdot10^{-6}$,
niezależnie od $L$ [954]. Stan zablokowany jest ciemny, z czynnikiem $R=(\Gamma T/\pi)^2$ [876, 877].

![Rys. 1. Tempo dryfu dJ/dt w funkcji J startu, wodór F = 0 i Ps o-Ps; F = 1 i p-Ps jednakowo do 4 cyfr](figures/prototyp/fig1_dryf.svg)

*Rys. 1.* Tempo dryfu $dJ/dt$ (dopasowanie liniowe od $t=5\cdot10^3$ j.a.) dla startów $J$ 0,30–0,90 [1275] i
1,40–1,60 [1273]; program local878, MODE 0, $C=137$. Zero między 1,50 i 1,55 wyznacza $J_b$ = 1,5422 (wodór) i
1,5425 (Ps). Wodór $F=1$ równa się $F=0$, p-Ps równa się o-Ps do 4 cyfr; rysunek pokazuje $F=0$ i o-Ps.

![Rys. 2. J(t) w wychwycie ze startu 0,95, wodór F = 0 i Ps o-Ps](figures/prototyp/fig2_wychwyt.svg)

*Rys. 2.* Wychwyt $0{,}95\to1$ [1275]: pierwsza chwila $|J-1|<0{,}005$ przy 384 367 j.a. (wodór $F=0$; $F=1$
384 374) i 193 325 j.a. (o-Ps; p-Ps 193 175).

Moment pędu $L=l+\tfrac12$ i działanie radialne $J_r=n_r+\tfrac12$ też są atraktorami, jeśli zegar $\chi$ dostaje
poślizg fazy $\pi$ na okres radialny: z poślizgiem ciągłym 15 / 15 startów trafia w stan [1017], ze skokiem
Maslowa 11 / 12 startów w każdym kanale [953]. Samej liczby $\pi$ pole pamięci nie dostarcza z wymaganą dokładnością
$10^{-3}$ rad [1018].

### 3.2. Relatywistyka, odrzut i człon Darwina

Energia orbit zablokowanych odtwarza wzór Sommerfelda w stosunku 0,9983–0,9998, precesja apsyd 1,0007–1,0012,
dla $F=0$ i $F=1$ jednakowo [906–945]. Odrzut poziomu jest średnią klasycznego członu Darwina dwóch ciał po torusie:
w pozytonium bez spinu człon Barkera–Glovera $-342{,}1674$ MHz odtworzony z resztą $+0{,}0021$ MHz [1169]. Część
bez spinu w torze 1116 to dokładny Darwin dwóch ciał: 1S $\kappa_0$ $-0{,}7401$ wobec Darwina $-0{,}744$, 2S
$-0{,}645$ z resztą $+0{,}041$ [1263]. Precesja spinu i płaszczyzny według BMT zgadza się do $6{,}6\cdot10^{-4}$
(wodór i Ps) [904, 959–961].

### 3.3. Linie z pełnej dynamiki

Średnia linia $2P_{3/2}-2P_{1/2}$ wodoru po składowych $F$ z dynamiki toru 1116 wynosi
10 969,0888 MHz = 2,733066 cm = 45,364506 µeV, $+0{,}0438$ MHz ($2{,}9\sigma$) od pomiaru Hagleya i Pipkina (1994)
[1163, 1173]. Jeśli faza spinora wchodzi do zegara $\chi$ (warunkowo, przełącznik SPHI), orbita $L=|\kappa|=j+\tfrac12$
daje strukturę Diraca z samego kształtu orbity: $n=2$ $-2{,}23\cdot10^{-3}$ od pomiaru [1064–1068, 1125].

W pozytonium rząd wiodący kontaktu i anihilacji wirtualnej (p-Ps i o-Ps osobno) wynika z dynamiki toru jako
przesunięcia fazowe $=$ LO do $10^{-5}$, spin–orbita i tensor do $10^{-3}$ [1222, 1229, 1231]. Z tymi samymi
importami QED co silnik i bez klasycznej odchyłki toru [1266, 1267, 1270]:

| linia | tor + QED | od pomiaru |
|---|---|---|
| 1S–2S o-Ps | 1 233 607 221,062 MHz = 243,020998 nm = 5,10178953 eV | $+4{,}662$ MHz, $+1{,}5\sigma$ (Fee i in. 1993) |
| HFS 1S | 203 392,916 MHz = 1,4740 mm = 841,1655 µeV | $+3{,}816$ MHz, $+5{,}2\sigma$ (Ritter i in. 1984); $-1{,}284$ MHz, $-0{,}6\sigma$ (Ishida i in. 2014) |
| $\nu_0$ o-Ps $n=2$ | 18 498,422 MHz = 16,2064 mm = 76,5033 µeV | $-2{,}60$ MHz (Gurung i in. 2020) |
| $\nu_1$ | 13 012,628 MHz = 23,0386 mm = 53,8159 µeV | $+0{,}21$ MHz (Hagena i in. 1993) |
| $\nu_2$ | 8 626,925 MHz = 34,7508 mm = 35,6781 µeV | $-1{,}02$ MHz (Sheldon i in. 2023) |

Linie prototypu są wtedy równe liniom silnika do 0,06 MHz [1267, 1270]: dynamika toru niesie całą klasyczną część
rzędu $\alpha^4$, a wyższe rzędy pozostają importami.

### 3.4. Przejście i skok fotonowy

Dudnienie kopii pola dwóch poziomów daje częstość przejścia $2\to1$ równą $E_2-E_1$ do $10^{-5}$, a energia fotonu
równa się $|\Delta E|$ do $2\cdot10^{-5}$ [882–888, 971–980]. Czas życia $2p$ wodoru zależy od konstrukcji kopii
(siedem konstrukcji daje 0,34–2,27 × pomiaru); przy $W=a_0/(2\mu)$ ze wspólnym polem prowadzącym wynosi
0,976 × 1,600 ns (F = 0 = F = 1), Ps 0,983 × 3,19 ns (QM) — to wynik warunkowy [979, 984, 1156].

W audycie [1325] wykonaliśmy skok $2P\to1S$ bez zatrzasku: orbita 1S startuje w polu i z fazami zostawionymi przez
długi bieg w stanie $2P$ i jest porównana z tą samą orbitą w pustym polu. Blokada $n=1$ trzyma we wszystkich
czterech kanałach: $\langle J\rangle-1$ wynosi dla wodoru $F=0$ $+2{,}1\cdot10^{-8}$, dla $F=1$ $+1{,}0\cdot10^{-7}$
(stary ślad nie sięga orbity 1S), dla p-Ps $+1{,}6\cdot10^{-8}$, dla o-Ps $+6{,}2\cdot10^{-5}$ (ślad zachodzi na
orbitę). W pozytonium stary ślad przesuwa poziom 1S o $-3{,}08$ MHz $=-0{,}0127$ µeV (o-Ps) i $-2{,}80$ MHz
$=-0{,}0116$ µeV (p-Ps), malejąco w czasie, mniej niż dryf poziomu w biegu bez skoku ($-198$ MHz między połówkami
okna). Ustawienie stanu po fotonie, które silnik modelu robi z definicji, nie zastępuje więc niczego, czego ruch w
polu nie dałby sam. Przebieg $J-1$ w czterech kanałach pokazuje rys. 3 [1333].

![Rys. 3. J − 1 po skoku 2P → 1S, cztery kanały, skok wobec pustego pola](figures/prototyp/fig3_skok.svg)

*Rys. 3.* $J-1$ po skoku $2P\to1S$ (tor 1116) w polu zostawionym przez $2P$ (linia ciągła) i w pustym polu (linia
przerywana), średnie w 300 przedziałach czasu [1325]. W wodorze krzywe się pokrywają; w Ps ślad pola $2P$ zmienia
amplitudę oscylacji, a średnia z okna $1$–$3\cdot10^5$ j.a. zostaje przy $1{,}6\cdot10^{-8}$ (p-Ps) i
$6{,}2\cdot10^{-5}$ (o-Ps).

---

## 4. Czego dynamika nie daje

Skala kwantowania jest wpisana, tak jak w kroplach długość fali Faradaya wyznacza promienie orbit. Prototyp ma
6 liczb (8 przy wariancie prowadzenia), 5 reguł, jedną funkcję i jedną postać prowadzenia [1181]:

- cel $2\pi n$ (zasada I) — dynamika daje przyciąganie do celu, nie sam cel [871, 872];
- poślizg $\pi$ na okres radialny — liczba z równania fali, przeniesienie do źródła wpisane [1018, 1178, 1180];
- $9/8$ i $\pi/C^2$ — warunkowo z orbit $L=|\kappa|$, bez przejścia do silnika [1125–1135, 1138];
- $\langle\mathbf S_1\cdot\mathbf S_2\rangle=+\tfrac14,-\tfrac34$ — długość spinu; $2/3$ kontaktu jest klasyczne [955, 1179];
- 2 wirtualnej anihilacji (tylko o-Ps) — QED [427, 1019];
- algebra kątowa reguły Q z długościami kwantowymi — tylko o-Ps $n=2$ [1222, 1238];
- reguła singletu $S=0$ — tylko p-Ps $2^1P_1$ [1211–1213];
- SPS, reguła $\Delta l$ i kształt stanu — zasada II [955, 981–984, 990].

Reguła Borna (zasada III) także nie wynika z pola: w prototypie dwuwymiarowym zwycięzca wśród modów startu odpowiada
Bornowi w 4 na 24 próbach [1054]. Czas życia $2p$ jest warunkowy (konstrukcja kopii), a postać prowadzenia P wybrał
autor [1116].

---

## 5. Miejsce wśród prac o fali pilotującej

Cechy: C1 atom Coulomba 3D dwóch ciał; C2 samozapisane pole z pamięcią i poziomy jako atraktory; C3 relatywistyka i
retardacja; C4 spin i BMT; C5 porównanie z pomiarami atomowymi; C6 przejścia i skok fotonowy [1331].

| praca | C1 | C2 | C3 | C4 | C5 | C6 |
|---|---|---|---|---|---|---|
| Fort i in., PNAS 2010 (Coriolis, 2D) | NIE | TAK | NIE | NIE | NIE | NIE |
| Perrard i in., Nat. Commun. 2014 (harmoniczny, 2D) | NIE | TAK | NIE | NIE | NIE | NIE |
| Tambasco i in., Chaos 2016 (2D siła $1/r$) | częściowo | TAK | NIE | NIE | NIE | NIE |
| López, Valani 2024/25 (megastabilne atraktory, 2D) | NIE | TAK | NIE | NIE | NIE | NIE |
| HQFT: Dagan, Durey, Darrow, Bush 2020–2024 | NIE | częściowo | TAK | NIE | NIE | NIE |
| Jamet, Drezet, Chaos 2021 (atom Bohra, pole zadane) | częściowo | NIE | częściowo | NIE | NIE | NIE |
| ten model (tor 1116) | TAK | TAK | TAK | TAK | TAK | TAK |

---

## 6. Wnioski

Pole zapisywane przez samą orbitę zamienia poziomy atomu Coulomba dwóch ciał w atraktory dynamiki. Ta sama dynamika
niesie całą klasyczną część struktury rzędu $\alpha^4$ — relatywistykę z odrzutem, dokładny człon Darwina dwóch ciał,
precesję spinów — oraz częstość przejścia, a stan po skoku fotonowym trzyma się bez zatrzasku. Liczby kwantowe, które
trzeba wpisać, to dokładnie te, które w kroplach wyznacza zewnętrzna skala fali: cel $2\pi n$, połówka Maslowa,
współczynniki kontaktowe i kształt stanu. Model pokazuje więc, gdzie przebiega granica między tym, co w kwantowaniu
atomu jest dynamiką pamięci fazy, a tym, co pozostaje regułą.

---

## Literatura (pomiary i prace porównawcze)

- Bickel W. S., Goodman A. S., 1966 — czas życia 2p wodoru 1,600(4) ns.
- Fee M. S. i in., Phys. Rev. Lett. 70, 1397 (1993) — 1S–2S pozytonium.
- Fort E., Eddi A., Boudaoud A., Moukhtar J., Couder Y., PNAS 107, 17515 (2010).
- Gurung L. i in., 2020 — $\nu_0$ pozytonium; Hagena D. i in., 1993 — $\nu_1$; Sheldon R. E. i in., 2023 — $\nu_2$.
- Hagley E. W., Pipkin F. M., 1994 — $2P_{3/2}-2P_{1/2}$ wodoru.
- Ishida A. i in., 2014; Ritter M. W. i in., 1984 — HFS 1S pozytonium.
- Jamet P., Drezet A., Chaos 31, 103120 (2021), arXiv:2106.08997.
- López Á. G., Valani R. N., arXiv:2410.12849.
- Perrard S., Labousse M., Miskin M., Fort E., Couder Y., Nat. Commun. 5, 3219 (2014).
- Tambasco L. D., Harris D. M., Oza A. U., Rosales R. R., Bush J. W. M., Chaos 26, 103107 (2016).
- Darrow D., Bush J. W. M., Symmetry 16, 149 (2024); Durey M., Bush J. W. M., Front. Phys. (2020).
