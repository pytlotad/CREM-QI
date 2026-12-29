# Kwantowanie przez atraktory samozapisanego pola w atomie Coulomba dwóch ciał ze spinem

*Szkic (audyt 1332; rysunki audyty 1333 i 1335, `figures/prototyp/`; metody audyt 1334, punkt 2.1). Wszystkie liczby pochodzą z audytów projektu CREM-QI; numery w nawiasach [NNN] odsyłają do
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
(postać P, tor 1116). Siła nie zależy od amplitudy pola, tylko od fazy. Linia $2P$ wodoru nie zależy od $U_0$ w oknie
$[10^{-8};10^{-6}]$ Ha [1158, 1163]; poziomy Ps sprawdzono przy $U_0$ od $2\cdot10^{-6}$ do $8\cdot10^{-6}$ Ha (punkt 2.1).

### 2.1. Metody numeryczne

**Jednostki i całkowanie.** Jednostki atomowe ($\hbar=e^2=1$, masy w $m_e$), prędkość światła $C=137$ j.a. (przełącznik
`C`; w pierwszych testach rdzenia $C=10$). Ruch obu cząstek i fazy zegarów całkuje metoda Rungego–Kutty 4. rzędu ze
stałym krokiem `H` (0,005 j.a. w linii A, 0,0025 j.a. w biegach postaci P). Ruch jest płaski, w układzie środka masy;
pola $\psi$, $\chi$ żyją na siatce kwadratowej o kroku `DX` w przestrzeni $\mathbf r=\mathbf x_2-\mathbf x_1$. Każdy zapis
ma jądro gaussowskie o szerokości `W`, dociera do pola z opóźnieniem `TAUEX` i gaśnie z tłumieniem `GAM`. Jeden wiersz
wyjścia programu to jeden cykl orbity (perycentrum lub pełny obrót).

**Dwie linie programów.** Wszystkie wyniki pochodzą z programów offline `audits/data/section-NNN/localNNN.cpp`; każdy
kolejny to poprzedni plus jeden przełącznik, który przy wartości domyślnej daje wyjście identyczne bajtowo z
poprzednikiem (sprawdzane przed każdym biegiem).

- *Linia A* (`local871.cpp` → `local878.cpp`, audyty 871–888): `MODE 0` — nierelatywistyczny Coulomb bez retardacji;
  prowadzenie siłą $\mathbf F=\kappa\nabla\,\mathrm{Re}[\psi(\mathbf r)e^{-i\varphi_s}]$, zależną od amplitudy pola;
  zegar `CLOCK 3`, $d\varphi/dt=\sum_i\mathbf p_i\cdot\mathbf v_i$, ze spinem faza minus $\sum_i m_{s,i}\Omega_{z,i}$ (rzuty spinów $m_{s,i}$)
  (Thomas–BMT). Z tej linii są baseny i wychwyt (rys. 1, 2): `W=2.0`, `DX=0.4000` (wodór), `W=4.0`, `DX=0.8000` (Ps),
  `H=0.005`, `C=137`.
- *Linia B, postać P (tor 1116)*: `local1104.cpp` z `FORM 1` — potencjał $V=U_0\cos(\arg\psi-\varphi)$ i to samo dla $\chi$
  z fazą radialną ($U_0=-\kappa$), siła niezależna od amplitudy — dalej `local1107.cpp` (`BETA`, w użyciu `BETA=0`),
  `local1159.cpp` (`WAUTO 1`: $W=a_0/(2\mu)$, $DX=W/5$), `local1214.cpp` (`SSD`, pole dipola partnera w BMT),
  `local1215.cpp` (`ANN`, faza wirtualnej anihilacji, tylko Ps), `local1325.cpp` (`DUMPF` / `LOADF`, skok z zachowaniem
  pól i faz); odgałęzienie `local1244.cpp` (`RCAN`, kanoniczny pęd Darwina w zegarze $\chi$). Program bazowy `MODE 1`:
  pola Liénarda–Wiecherta partnera w chwili opóźnionej (`XRET 1`), reakcja Landaua–Lifszyca (`LL 1`) i jej jawny zwrot
  uśredniony po orbicie (`SRET 1`, `SAVG 1`); zegar $\chi$ to działanie radialne (`RCLK 1`) ze skokiem $-\pi/2$ w każdym
  punkcie zwrotnym (`MAS 1`). Z tej linii są też baseny i wychwyt toru 1116 (rys. 1b, 2b): ustawienia biegów 1325,
  orbity kołowe, `TEND=50000` (starty 0,80–1,60) i `TEND=300000` (start 0,95).

Parametry biegów postaci P w audycie 1325: wodór `GAM=7.559e-9` ($=1/(2\tau_{2p})$), `KAPPA=-2e-07` ($U_0=2\cdot10^{-7}$ Ha);
Ps `GAM=3.781558e-09`, `KAPPA=-4e-06` ($U_0=4\cdot10^{-6}$ Ha, w oknie sprawdzonym dla Ps, zob. niżej);
`H=0.0025`; kanały przez `MS1`, `MS2` (wodór $F=0$: $-\tfrac12,+\tfrac12$; $F=1$: $+\tfrac12,+\tfrac12$; dla Ps p-Ps
i o-Ps tak samo).

**Niezależność od $U_0$.** Okno sprawdzano osobno dla każdej wielkości, porównując biegi różniące się tylko $U_0$:

- linia $2P$ wodoru ($F=0$ i $F=1$): $U_0=10^{-8}$, $10^{-7}$, $2\cdot10^{-7}$ i $10^{-6}$ Ha, reszta linii zmienia się
  najwyżej o 0,0062 MHz $=2{,}6\cdot10^{-5}$ µeV (0,0002 MHz przy $10^{-8}$ Ha); bez prowadzenia ($U_0=0$) o 0,0318 MHz
  $=1{,}3\cdot10^{-4}$ µeV przy rozrzucie okien 0,1965 MHz [1158, 1163];
- poziom $S$ $(n,L)=(2,\tfrac12)$ bez spinu: $U_0=2\cdot10^{-6}$ i $4\cdot10^{-6}$ Ha, $Q=D/T$ 1,00005 i 1,00006 (wodór),
  1,00008 i 1,00010 (Ps); podwojenie $U_0$ przesuwa poziom o $-0{,}346$ MHz $=-1{,}43\cdot10^{-3}$ µeV (wodór) i
  $-0{,}365$ MHz $=-1{,}51\cdot10^{-3}$ µeV (Ps) [1204];
- poziom $P$ $(2,\tfrac32)$ Ps bez spinu, te same $U_0$: $-0{,}033$ i $-0{,}109$ MHz od celu, zmiana $-0{,}076$ MHz
  $=-3{,}1\cdot10^{-4}$ µeV [1205];
- poziom 1S Ps bez spinu: $4\cdot10^{-6}$ i $8\cdot10^{-6}$ Ha, $-6{,}988$ i $-6{,}825$ MHz od celu, zmiana $+0{,}163$ MHz
  $=+6{,}7\cdot10^{-4}$ µeV [1207];
- część spinowa $2^3P$ o-Ps ($M_S=+1$): $2\cdot10^{-6}$ i $4\cdot10^{-6}$ Ha, $+3655{,}151$ i $+3655{,}221$ MHz, zmiana
  $+0{,}070$ MHz $=+2{,}9\cdot10^{-4}$ µeV [1214];
- kontakt i anihilacja 1S o-Ps: $4\cdot10^{-6}$ i $8\cdot10^{-6}$ Ha, stosunek $1+5{,}8\cdot10^{-7}$ [1217];
- kontakt 1S p-Ps: te same $U_0$, $-87\,811{,}053$ i $-87\,811{,}070$ MHz (stosunek $1+1{,}9\cdot10^{-7}$); nadsubtelna 1S
  zmienia się o $+0{,}094$ MHz $=+3{,}9\cdot10^{-4}$ µeV [1337].

Ps jest więc sprawdzone w oknie $[2\cdot10^{-6};8\cdot10^{-6}]$ Ha, w którym leżą jego biegi 1325 i 1335 ($4\cdot10^{-6}$ Ha);
okna wodoru i Ps pokrywają się tylko dla poziomu $S$ bez spinu [1204]. Dla p-Ps sprawdzono kontakt 1S [1337];
części spinowej $2^1P$ p-Ps przy dwóch $U_0$ nie liczono, a poziomów Ps poniżej $2\cdot10^{-6}$ Ha nie ma. Przesunięcia poziomów przy
podwojeniu $U_0$ (do 0,37 MHz) są małe wobec linii Ps, ale większe od błędu odczytu linii $2P$ wodoru.

**Odczyty.** Działanie cyklu $J$ to $\frac1{2\pi}\oint\mathbf p\cdot d\mathbf x$ z poprawką na ruch środka masy
$J_{orb}=J_{tot}+L_{cm}\,p$ (od audytu 1112; $p$ — obrót perycentrum na cykl); w linii A działanie orbitalne
$J_\varphi=J_{tot}-(m_{s,1}\Phi_1+m_{s,2}\Phi_2)/2\pi$ (fazy spinów $\Phi_i$). Poziom energii to średnia czasowa energii po cyklu
`EJs` (z $\gamma-1$ liczonym bez kasowania cyfr, przełącznik `CMD 1`). Linie to różnice poziomów z okien czasu, z
błędem odczytu 0,01–0,02 MHz dla $2P$ wodoru [1114]. Tempo dryfu na rys. 1 to dopasowanie liniowe $J_\varphi(t)$ od
$t=5\cdot10^3$ j.a.

**Przypisanie wyników do programów.** „Offline” oznacza analizę zapisanych wyników bez nowego biegu.

| punkt | wynik | audyty | program |
|---|---|---|---|
| 2 | niezależność od $U_0$ | 1158; 1163, 1204, 1205, 1207; 1214; 1217, 1337 | `local1107.cpp`; `local1159.cpp`; `local1214.cpp`; `local1215.cpp` |
| 3.1 | blokada $J=n$ we wszystkich kanałach | 949; 1055; 1056 | `local947.cpp`; offline (archiwa 871–891); `local878.cpp` |
| 3.1 | baseny, $J_b$, wychwyt (rys. 1, 2) | 1273, 1275; 1274 | `local878.cpp`; offline (model pierścienia) |
| 3.1 | baseny i wychwyt w torze 1116 (rys. 1b, 2b) | 1335 | `local1325.cpp` |
| 3.1 | czas wychwytu $\propto1/U_0$; krzywa tempa | 1337, 1338; 1339 | `local1325.cpp`; offline |
| 3.1 | granica $J_b=n+\tfrac12$ przy $n=2/3$ i innym $U_0$ | 1340 | `local1325.cpp` |
| 3.1 | opóźnienie fazy $D$ przy poziomie i na granicy | 1341 | offline (kolumny PHD `local1325.cpp`) |
| 3.1 | $D$ jako suma śladów; mapa wychwytu | 1342 | offline (kolumny PHD `local1325.cpp`) |
| 3.1 | $dJ/dt=U_0J\sin D$ z postaci siły | 1343 | offline (`local1325.cpp`, linie 275–277, 319–320) |
| 3.1 | wychwyt w polu wczytanym z orbity $J=1$ | 1344 | `local1325.cpp` |
| 3.1 | opóźnienie wychwytu od długości pola $N$ | 1345 | `local1325.cpp` |
| 3.1 | odchyłka gradientu a rozrzut $D$ w cyklu | 1346 | offline (kolumny PHD `local1325.cpp`) |
| 3.1 | odchyłka gradientu a siatka ($DX=W/7{,}5$, $W/10$) | 1347 | `local1325.cpp` |
| 3.1 | odchyłka gradientu a ruch radialny | 1348 | offline (kolumny `rmin`, `rmax`, PHD `local1325.cpp`) |
| 3.1 | dolna granica czasu wychwytu | 1351 | offline (archiwa `local1325.cpp`) |
| 3.1 | czynnik $R$ a start $J_0$ | 1352 | `local1325.cpp` |
| 3.1 | muonium: spójność $\chi$ z fazą spinora i bez | 1355 | `local1325.cpp` |
| 3.1 | prawdziwe mionium: spójność $\chi$ i $R$ | 1356 | `local1325.cpp` |
| 3.1 | wychwyt na torus Langera 1S | 1357 | `local1325.cpp` |
| 3.1 | spójność $\chi$ wg fazy na obieg | 1358 | offline (archiwa `local1325.cpp`) |
| 3.1 | skalowanie masy i spin w równaniach | 1353 | offline (`local1325.cpp`, linie 182, 247, 260–269, 336–346, 377–382) |
| 3.1 | spójność $\chi$ i faza spinora w Ps | 1354 | offline (archiwa `local1325.cpp`) |
| 3.1 | gęstość kontaktu na torusie 1S | 1360; 1184 | offline (kolumny `rmin`, `rmax` archiwów `local1325.cpp`); offline (`ana1184.py`) |
| 3.1 | wybór torusu 1S ze startów pośrednich | 1361 | `local1325.cpp` |
| 3.1 | długie biegi Ps: zatrzask na elipsie Langera | 1369 | `local1325.cpp` |
| 3.1 | długi bieg Ps ze startu 0,9: dryf ku kołu | 1377 | `local1325.cpp` |
| 3.1 | granica basenu elipsy Langera i koła Ps (starty 0,78–0,87) | 1382 | `local1325.cpp` |
| 3.1 | lądowanie Ps w 1S: udział ponad siodłem wobec pomiaru czasu życia | 1391 | offline (liczby z 1377, 1382, reguła lądowania z `crem_interactions.cpp`) |
| 3.1 | statystyka z rodziny $J=1$ | 1370 | offline (archiwa `local1325.cpp`) |
| 3.1 | zespół $L\,dL$: położenie, momenty, kontakt, kształt zaniku | 1392 | offline (analityczne orbity Keplera) |
| 3.1 | torus 1S w polu elektrycznym: polaryzowalność | 1394 | offline (model sekularny z precesją Sommerfelda) |
| 3.1 | prototyp w polu elektrycznym: indukowany dipol | 1395 | `local1395.cpp` |
| 3.1 | torus 1S w polu elektrycznym: pełny ruch 3D, pochylanie płaszczyzny | 1396 | `p1396.cpp` (jedno ciało, orbita 3D) |
| 3.1 | polaryzowalność 1S z reguł Q + B (korespondencja Borna) | 1406 | offline (`p1406.py`) |
| 3.1 | gaszenie 2S polem E: reguła Q wobec sztywnego peryapsis | 1408 | offline (`p1408.py`) |
| 3.1 | torus 2S w polu E: precesja Starka wobec Sommerfelda, próg fotonu | 1410 | offline (`p1410.py`) |
| 3.1 | trwałość koła Ps do $5{,}2\cdot10^6$ j.a. (ponad $\tau$ p-Ps) | 1400 | `local1325.cpp` |
| 3.1 | $E=$ Bohr($J$); stan ciemny | 954; 876, 877 | `local952.cpp`; `local876.cpp`, `local877.cpp` |
| 3.1 | ciemność w programie bazowym: moc Larmora i jej zwrot | 1402 | offline (biegi R `local1325.cpp`) |
| 3.1 | źródło $\lvert\psi\rvert^2$ zamiast zwrotu w programie bazowym | 1403 | `local1325.cpp` |
| 3.1 | samoreakcja na konto pola zamiast zwrotu | 1404 | `local1404.cpp` |
| 3.1 | siła prowadzenia a konto pola w 1S wodoru | 1405 | `local1404.cpp` |
| 3.1 | opór „tylko w dół” a rozpad 2P | 1407 | offline (`p1407.py`) |
| 3.1 | $L$ i $J_r$ jako atraktory | 1017; 953; 1018 | `local1017.cpp`; `local952.cpp`; `lock744.cpp` |
| 3.2 | Sommerfeld, precesja apsyd | 906–945 | `local904.cpp`, `local923.cpp` |
| 3.2 | odrzut = Darwin dwóch ciał | 1169; 1263 | `local1159.cpp`; `local1244.cpp` |
| 3.2 | precesja spinu BMT | 904; 959–961 | `local904.cpp`; `local952.cpp`, `local961.cpp` |
| 3.3 | linia $2P$ wodoru | 1163; 1173 | `local1159.cpp`; offline |
| 3.3 | struktura Diraca z kształtu orbity | 1064–1068; 1125 | `local888.cpp`, `local1065.cpp`; `local1107.cpp` |
| 3.3 | kontakt i anihilacja Ps $=$ LO | 1222; 1229; 1231 | offline; `local1215.cpp`; offline |
| 3.3 | linie Ps tor + QED | 1266, 1270; 1267 | offline; `local1159.cpp`, `local1214.cpp` |
| 3.4 | częstość i bilans przejścia | 882–888; 971–980 | `local882.cpp`–`local888.cpp`; `local971.cpp`, `local979.cpp` |
| 3.4 | czas życia $2p$ | 979; 984; 1156 | `local979.cpp`; `local984.cpp`; `local1153.cpp` |
| 3.4 | skok $2P\to1S$ (rys. 3) | 1325 | `local1325.cpp` |

Każdy bieg ma prerejestrację zapisaną w repozytorium przed uruchomieniem (`preregNNN.txt`), skrypt biegów i
`PROVENANCE.txt`; archiwa wyjść leżą w `audits/data/section-NNN/runs/`.

---

## 3. Wyniki

### 3.1. Poziomy jako atraktory

Blokada $J=n$ trzyma się z dokładnością $J-n\le2{,}4\cdot10^{-5}$ we wszystkich kanałach — wodór $F=0$ i $F=1$,
pozytonium p-Ps i o-Ps [949, 1055, 1056]. Start z $J$ między poziomami dryfuje ku najbliższemu. W torze 1116
(local1325, postać P) granica basenów między $n=1$ i $n=2$ leży w połowie, przy $J_b=1{,}500$: zero tempa dryfu
między startami 1,50 i 1,55 wypada przy 1,5001 dla wodoru $F=0$ i $F=1$ oraz o-Ps i przy 1,5002 dla p-Ps. Wychwyt
$0{,}95\to1$ trwa tam 259 161 j.a. w wodorze ($F=0$ i $F=1$) oraz 12 977 j.a. (o-Ps) i 12 965 j.a. (p-Ps) przy $U_0$
20 razy większym [1335; rys. 1b, 2b]. W Ps czas wychwytu jest odwrotnie proporcjonalny do $U_0$: przy $2\cdot10^{-6}$,
$4\cdot10^{-6}$ i $8\cdot10^{-6}$ Ha iloczyn $t\,U_0$ wynosi 0,05183, 0,05191 i 0,05196 (o-Ps; p-Ps 0,05183, 0,05186,
0,05196; jednostki atomowe), wykładnik 0,998 [1337]. W wodorze przy $2\cdot10^{-7}$, $5\cdot10^{-7}$ i $10^{-6}$ Ha iloczyn wynosi 0,05183, 0,05183 i
0,05184 ($F=0$ i $F=1$ jednakowo, wykładnik 1,0000), średnio 0,11 % mniej niż w Ps [1338]: czas wychwytu ze startu 0,95
to ok. $0{,}052/U_0$ j.a. przy innej masie zredukowanej i szerokości śladu. $U_0$ nie wpływa na poziomy, ale ustala skalę czasu
dochodzenia do nich. Tempo $(dJ/dt)/U_0$ jako funkcja $J$ jest jedną krzywą dla wodoru i Ps, obu kanałów spinowych i
wszystkich $U_0$ (do 1 %): rośnie od 0,77 przy $J=0{,}9575$ do 0,99 przy $J=0{,}9925$ i nie ma postaci
$\sin2\pi(1-J)$ [1339]. Stała 0,052 jest całką tej krzywej od 0,95 do 0,995. Z wyprowadzonego niżej $dJ/dt=U_0J\sin D$ wynika dolna granica $U_0t\ge|\ln(J_{cap}/J_0)|$, równa 0,0463 dla $0{,}95\to0{,}995$; spełniają ją wszystkie 34 biegi z wychwytem [1351]. W pustym polu czas przekracza ją o czynnik $R$ zależny od startu: 1,135–1,136 (0,85), 1,119–1,120 (0,90 i 0,95), 1,128–1,129 (0,97) i 1,143–1,144 (0,98), jednakowo w czterech kanałach; nadmiar powstaje w pierwszej tercji drogi $\ln J$, czyli w przejściu od pustego pola, a mapa śladów (niżej) oddaje ten kształt U do 0,5–0,9 % blisko poziomu i zawyża go o 2,6 % przy starcie 0,85 [1351, 1352]. Równość dla wodoru i Ps wynika z konstrukcji: w granicy nierelatywistycznej skalowanie $r\to r/\mu$, $t\to t/\mu$ usuwa masę zredukowaną z równań prototypu, a $U_0t$ jest jego niezmiennikiem; masy osobno wchodzą tylko członami rzędu $1/C^2\approx5\cdot10^{-5}$, a spin tylko przez fazy źródła, nie przez siły [1353]. Wychwyt nie odróżnia więc par cząstek ani stanu trwałego od anihilującego; zanik Ps leży poza prototypem. Tempo dąży do $U_0$, bo opóźnienie fazy pola
$D=\arg\psi-\varphi$ dąży do $\pm\pi/2$, czyli do największego momentu siły potencjału $V=U_0\cos D$: średnie $|\sin D|$ w cyklu rośnie
od 0,805 przy $J=0{,}9575$ do 0,996 (wodór, $F=0$ i $F=1$), 0,987 (o-Ps) i 0,988 (p-Ps) przy $J=0{,}9925$, a cały moment pochodzi z pola $\psi$ [1341].
Moment siły na orbitę wynosi z samej postaci siły dokładnie $U_0\sin D\,\partial_\theta\arg\psi$ (człon amplitudy znika), a gradient fazy pola wzdłuż orbity równa się $J$ do 0,41 % (wodór $F=0$ i $F=1$ do 0,26 %, o-Ps i p-Ps do 0,41 %); $J$ zmienia się tylko przez ten moment (do $5\cdot10^{-5}$ w wodorze i 0,21 % w Ps), więc $dJ/dt=U_0J\sin D$ [1341, 1343]. Odchyłka gradientu od $J$ nie wynika z dryfu $J$ między śladami; jej przyczyny nie znamy [1343]. Rozrzut $D$ w obrębie cyklu ($|\langle e^{iD}\rangle|=1-0{,}34(1-J)^2$, tak samo w wodorze i Ps) wyjaśnia z niej tylko 25–30 % w wodorze i mniej w Ps; reszta, $-(0{,}6$–$1{,}1)(1-J)^2$, to prawdziwa różnica gradientu w miejscu cząstki [1346]. Nie tworzy jej siatka: przy $DX=W/7{,}5$ i $W/10$ reszta w wodorze ($F=0$, $F=1$) wynosi −0,00200 i −0,00204 wobec −0,00193 przy $W/5$, w o-Ps i p-Ps −0,0033 i −0,0034 wobec −0,0032 i −0,0033, i nie zależy od $U_0$ [1347]. Nie tworzy jej też ruch radialny: względna amplituda drgań promienia w cyklu zmienia się z $U_0$ 2,6–2,75 raza w wodorze i 0,3–0,4 raza w Ps, a średnia reszta tylko o 1 % i 18 % [1348]. Przyczyny reszty nie znamy; na czas wychwytu wpływa poniżej 0,3 %. Samo $D$ wynika bez parametrów
z budowy pola: ślad jest nanoszony z opóźnieniem 0,3 obiegu, więc pole w miejscu cząstki to suma śladów z poprzednich obiegów,
każdy z fazą źródła z tamtej chwili. Ta suma, policzona z historii faz biegów, odtwarza $D$ w cyklu z medianą różnicy 0,010 rad i $|\sin D|$
w przedziałach do 0,013 we wszystkich czterech kanałach [1342]. Mapa zamknięta (ta sama suma plus wyprowadzone $dJ/dt=U_0J\sin D$, start 0,95, puste pole)
daje $t\,U_0=0{,}0523$ wobec zmierzonych 0,0518 (wodór) i 0,0519 (o-Ps), krzywą tempa do 1,4 % i niezależność od $U_0$ [1342].
Krzywa i stała 0,052 zależą jednak od startu: ze startu 0,90 $t\,U_0=0{,}114$, ze startu 0,97 0,029, bo pole na starcie jest puste,
a ślady z pierwszych obiegów nie zanikają. Wspólność wodoru i Ps bierze się stąd, że przy $W=a_0/2\mu$ wagi śladów zależą tylko od $J$ [1342]. Stała 0,052 dotyczy pustego pola na starcie: w polu zostawionym przez orbitę $J=1$ (5·10⁴ j.a.) start z 0,95 nie zostaje wychwycony w czasie biegu — $J$ zostaje 0,9500 ± 0,0001 w wodorze ($F=0$, $F=1$, do 3·10⁵ j.a.) i 0,9499–0,9504 w o-Ps i p-Ps (do 5·10⁴ j.a.), jak przewidziała ta sama suma śladów, bo faza starego pola przesuwa się wobec orbity o $2\pi(1-J)$ na obieg i $D$ obraca się jednostajnie ($|\sin D|=0{,}637=2/\pi$) [1344]. To nie trwała blokada, tylko opóźnienie bez progu: pole z $N=5$, 10, 20 obiegów daje wychwyt po $t\,U_0=0{,}0961$, 0,1475, 0,2536 w wodorze ($F=0$ i $F=1$) oraz 0,0963–0,0962, 0,1474–0,1473, 0,2542–0,2541 w o-Ps i p-Ps, czyli $t\,U_0\approx0{,}048+0{,}0102\,N$, jak przewiduje ta sama suma śladów (nachylenie 0,0103–0,0107); dla pola z 1344 dawałoby to $t\,U_0\sim81$ w wodorze i $\sim41$ w Ps [1345]. Granica w połowie nie zależy od $n$ ani od $U_0$:
między $n=2$ i $n=3$ zero tempa wypada przy $J_b=2{,}4999$ i $2{,}5009$ (wodór $F=0$, $F=1$) oraz $2{,}5006$ (o-Ps) i $2{,}4992$ (p-Ps), a w wodorze
przy $U_0=10^{-6}$ Ha granica $n=1/2$ leży przy 1,4998 ($F=0$) i 1,5001 ($F=1$) [1340]. Moment nie znika tam w każdym cyklu: na granicy średnie $|\sin D|$ wynosi 0,45–0,49
(przewidywaliśmy $\le0{,}1$), a średnie $\sin D$ jest bliskie zera ($|\cdot|\le0{,}014$), bo cykle mają na przemian $\sin D\approx0$ i $\sin D\approx\pm1$
(obserwacja po fakcie) [1341]; tę naprzemienność odtwarza ta sama suma śladów
(częstość zmiany znaku do 0,009) [1342]. Że ten wzór powtarzający się co dwa obiegi wynika z różnicy faz $\pi$ na obieg wobec obu sąsiednich poziomów, to
nasza interpretacja; sprawdzony jest jej skutek $J_b=n+\tfrac12$ [1340].
W prostszej linii A (program local878, MODE 0, siła zależna od amplitudy pola, $C=137$) granica leży przy
$J_b\approx1{,}542$, dla wodoru i Ps jednakowo [1273, 1274]. Od dołu poziom $n=1$
przyciąga od ~0,38 w górę, a wychwyt $0{,}95\to1$ trwa $3{,}84\cdot10^5$ j.a. w wodorze i $1{,}93\cdot10^5$ j.a. w Ps,
zgodnie z prostym modelem pierścienia [1275]; tempo dryfu linii A pokazuje rys. 1, a przebieg wychwytu rys. 2
[1333]. Energia równa się energii Bohra przy danym $J$ do $4{,}6\cdot10^{-6}$,
niezależnie od $L$ [954]. Stan zablokowany jest ciemny, z czynnikiem $R=(\Gamma T/\pi)^2$ [876, 877], gdy promieniuje gęstość $|\psi|^2$ pola. W programie bazowym (linia od 901) ten mechanizm jest wyłączony: cząstka promieniuje pełną mocą Larmora, a jawny zwrot (`SAVG 1`) oddaje ją do $10^{-8}$, więc ciemność jest tam wyborem modelowym [1402]. Zwrot można zastąpić źródłem $|\psi|^2$ (`RR 2`): stan 1S jest wtedy ciemny ($8\cdot10^{-11}$ mocy Larmora w wodorze, $8\cdot10^{-12}$ w Ps), a blokady trzymają [1403]. Konto pola zamiast zwrotu (samoreakcja wpłaca do pola, prowadzenie oddaje) nie trzyma 1S wodoru: pole oddaje 0,2 % i orbita spada; w Ps trzyma przy przesunięciu 1S o ~13–15 GHz, a 2P nie schodzi sam [1404]. Przy prowadzeniu 5–20 razy silniejszym konto trzyma też 1S wodoru, kosztem przesunięcia o −6,9 do −1,4 GHz [1405]. Opór tylko ze składowych „w dół” nie daje rozpadu 2P: tempo z własnej orbity chybia (0,18–14,9 ns wobec 1,600(4) ns), a przy poprawnym tempie blokada trzyma 2P [1407].

![Rys. 1. Tempo dryfu dJ/dt w funkcji J startu, wodór F = 0 i Ps o-Ps; F = 1 i p-Ps jednakowo do 4 cyfr](figures/prototyp/fig1_dryf.svg)

*Rys. 1.* Tempo dryfu $dJ/dt$ (dopasowanie liniowe od $t=5\cdot10^3$ j.a.) dla startów $J$ 0,30–0,90 [1275] i
1,40–1,60 [1273]; program local878, MODE 0, $C=137$. Zero między 1,50 i 1,55 wyznacza $J_b$ = 1,5422 (wodór) i
1,5425 (Ps). Wodór $F=1$ równa się $F=0$, p-Ps równa się o-Ps do 4 cyfr; rysunek pokazuje $F=0$ i o-Ps.

![Rys. 2. J(t) w wychwycie ze startu 0,95, wodór F = 0 i Ps o-Ps](figures/prototyp/fig2_wychwyt.svg)

*Rys. 2.* Wychwyt $0{,}95\to1$ [1275]: pierwsza chwila $|J-1|<0{,}005$ przy 384 367 j.a. (wodór $F=0$; $F=1$
384 374) i 193 325 j.a. (o-Ps; p-Ps 193 175).

![Rys. 1b. Tempo dryfu dJ/dt w torze 1116, wodór F = 0 i o-Ps, granica basenów przy 1,500](figures/prototyp/fig1b_dryf_tor1116.svg)

*Rys. 1b.* Tempo dryfu w torze 1116 (local1325, postać P, MODE 1; orbity kołowe; dopasowanie od $t=5\cdot10^3$ j.a.,
biegi do $5\cdot10^4$ j.a., start 0,95 na oknie $5\cdot10^3$–$5\cdot10^4$) [1335]. Wodór przy $U_0=2\cdot10^{-7}$ Ha, Ps przy
$4\cdot10^{-6}$ Ha; osobne skale. Linia kropkowana: $J_b$ linii A. $F=1$ jak $F=0$ i p-Ps jak o-Ps do 0,5 % (poza
startem 1,50, gdzie tempo jest bliskie zera).

![Rys. 2b. J(t) w wychwycie ze startu 0,95 w torze 1116, wodór F = 0 i o-Ps](figures/prototyp/fig2b_wychwyt_tor1116.svg)

*Rys. 2b.* Wychwyt $0{,}95\to1$ w torze 1116 [1335]: pierwsza chwila $|J-1|<0{,}005$ przy 259 161 j.a. (wodór, $F=0$
i $F=1$) i 12 977 j.a. (o-Ps; p-Ps 12 965).

Moment pędu $L=l+\tfrac12$ i działanie radialne $J_r=n_r+\tfrac12$ też są atraktorami, jeśli zegar $\chi$ dostaje
poślizg fazy $\pi$ na okres radialny: z poślizgiem ciągłym 15 / 15 startów trafia w stan [1017], ze skokiem
Maslowa 11 / 12 startów w każdym kanale [953]. Samej liczby $\pi$ pole pamięci nie dostarcza z wymaganą dokładnością
$10^{-3}$ rad [1018].

**Torus 1S a liczba spinów na orbicie.** Zegar pola $\chi$ zmienia fazę na obieg o $2\pi(J_r-n_T/4+\sum m_s)$, gdzie $n_T$ to liczba punktów zwrotu na obieg, a suma obejmuje spiny związane z rozetą (faza spinora, przełącznik SPHI); we wszystkich 22 biegach ta równość zachodzi do $1{,}3\cdot10^{-5}$ [1358]. Ślady $\chi$ z kolejnych obiegów dodają się tylko wtedy, gdy ta faza jest wielokrotnością $2\pi$. Para z jednym lekkim spinem krążącym wokół cięższego partnera (wodór, muonium) spełnia to na kole $L=|\kappa|=1$ (1S$_{1/2}$), a para z dwoma równorzędnymi spinami (Ps, prawdziwe mionium) dopiero na elipsie Langera $L=\tfrac12$, $J_r=\tfrac12$, bo suma dwóch spinów $\tfrac12$ jest całkowita i nie kompensuje kroku Masłowa [1354, 1355, 1356, 1357]. Ta sama reguła wybiera więc fazę spinu i kształt torusu 1S (tabela niżej); faza spinora obu cząstek Ps tego nie zmienia i jej odrzucenie zostaje [1354]. Pole $\chi$ nie wpływa na wychwyt na kole ($R$ muonium jest takie samo z fazą spinora i bez niej [1355]), ale $R$ zależy od kształtu torusu: 1,079 dla Ps na elipsie wobec 1,119 na kole [1357]. Spójność oceniamy fazą na obieg; cch (zgodność pola z fazą w miejscu cząstki) zgadza się z nią na kole, ale nie na elipsie (wodór na elipsie: cch 0,84–0,85 przy fazie $+0{,}47\cdot2\pi$, a $L$ dryfuje do 0,53) [1357, 1358]. Reguła mówi, który torus jest spójny, ale dynamika nie prowadzi na niego z każdego startu: ze startów $L/J$ 0,6, 0,75 i 0,9 wszystkie biegi łapią najpierw działanie całkowite $J=1$ ($J_r+L=1$), po czym wodór (F = 0 i F = 1) dryfuje ku kołu ($\Delta L$ od $+0{,}013$ do $+0{,}022$), a Ps (o-Ps i p-Ps) ku elipsie tylko ze startu 0,6 ($L$ 0,573 na końcu) i stoi przy 0,75 i 0,9 ($L$ 0,746 i 0,900 na końcu); wybór torusu 1S Ps zostaje więc warunkiem stanu początkowego [1361]. Dłuższe biegi ($3\cdot10^5$ j.a.) to zawężają: Ps ze startu 0,6 dochodzi do $L=0{,}5000$ i zatrzaskuje $\chi$ (faza na obieg $0{,}00000\cdot2\pi$, o-Ps i p-Ps), a start 0,75 nie stoi, tylko dryfuje ku elipsie z przyspieszeniem ($L$ 0,699 i 0,701 na końcu); warunkiem stanu początkowego zostaje tylko basen elipsy (start 0,9 stał przez $6\cdot10^4$ j.a.) [1369]. Start 0,9 jednak nie stoi: w biegu 40 razy dłuższym ($2{,}4\cdot10^6$ j.a.) dryfuje ku kołu ($L$ 0,998 o-Ps, 0,9996 p-Ps, $\chi$ niespójne), gdzie gęstość kontaktu jest połowiczna, a czas życia 283 ns / 250 ps wykluczony pomiarem; Ps ma więc w prototypie dwa atraktory 1S, granica basenów leży między startami 0,75 a 0,9, a wybór torusu 1S zostaje warunkiem stanu początkowego [1377]. Cztery starty pośrednie zawężają granicę do przedziału między 0,81 a 0,84 (klasy: elipsa, elipsa, koło, koło w obu kanałach; zero dryfu przy ok. 0,82–0,83); start 0,84 najpierw cofa się, a potem odchodzi ku kołu, więc dwa atraktory rozdziela jedno siodło, przy którym p-Ps ucieka dwa razy szybciej niż o-Ps [1382]. Gdyby Ps powstawał wprost w 1S z kształtem klasycznie statystycznym (waga $L\,dL$ — ten sam zespół, który w chwili wychwytu daje rozkład pędu 1s [1370]), ponad siodłem znalazłoby się 32 % p-Ps i 31 % o-Ps, a średni czas życia wyniósłby 165 ps i 186 ns, tysiąc razy ponad udział dopuszczony pomiarem ($2{,}7\cdot10^{-4}$ i $3{,}1\cdot10^{-4}$); reguła silnika $L=(l+\tfrac12)\hbar$ ląduje przy $\tfrac12$ i daje udział zero — lądowanie przy $(l+\tfrac12)\hbar$ jest więc warunkiem, o ile stan przy kole trwa cały czas życia (sprawdzone do 58 ps) [1391]. Wychwyt zachowuje kształt orbity ($L/J$ do 0,016 w 20 biegach), więc zespół startów jednorodny w $L^2$ daje na rodzinie $J=1$ rozkład pędu stanu 1s (mikrokanoniczny zespół Keplera, teoria, nie odniesienie); dryf, który wybiera torus 1S, ściąga jednak ten zespół: $\langle p^4\rangle$ (1s: 5) przy $\tau=U_0t=2$ wynosi 2,06 i 2,09 dla wodoru F = 0 i F = 1 oraz 5,04 dla o-Ps i p-Ps przy odległości KS 0,057; statystyka Borna jest więc obecna tylko w chwili wychwytu [1370]. Ten sam zespół daje dokładnie $\langle 1/r\rangle=1$, $\langle 1/r^2\rangle=2$ i średnią gęstość kontaktu 1, ale nie położenie (1s ma 23,8 % wagi poza $r=2a_0$, dokąd orbita nie sięga; $\langle r^2\rangle$ 1,75 zamiast 3) ani kształtu zaniku: mieszanina temp $1/(2L\tau_1)$ daje w oknie $[\tau_1, 5\tau_1]$ czas 1,54 $\tau_1$, wykluczony pomiarem o tysiące σ w obu kanałach [1392]. W polu elektrycznym ten sam torus uśrednia swój stały dipol (1,299 $ea_0$) precesją apsyd w 1,4 ps, lecz kąt peryapsis trzyma tylko sztywność rzędu $\alpha^2$: polaryzowalność $2{,}11\cdot10^4$ j.a. wobec zmierzonych 4,503(49) j.a. (Schwerdtfeger, Nagle 2019), około 5000 razy za dużo [1394]. Pełny ruch 3D z polem prostopadłym do płaszczyzny orbity daje średnią po orientacjach $2{,}54\cdot10^4$ j.a., około 5600 razy za dużo [1396]. Prototyp w polu statycznym (napęd i zatrzask $\chi$ włączone) daje w płaszczyźnie $8{,}7\cdot10^3$ j.a. dla wodoru i $1{,}5\cdot10^5$ j.a. dla Ps, 0,74–0,91 modelu sekularnego: zatrzask nie usztywnia kąta peryapsis [1395]. Reguła dozwolonych torusów tłumaczy, dlaczego tego członu nie powinno być (przy $n=1$ nie ma torusu $L=3/2$), ale korespondencja Borna w punkcie środkowym nie daje reszty: suma Kramersa–Heisenberga dla 1S rozbiega [1406]. Przy $n=2$ ta sama reguła dopuszcza człon wewnątrzpowłokowy i daje gaszenie 2S polem E zgodne z pomiarem jakościowym, a reguła sztywnego peryapsis by go nie dała [1408]. Sama dynamika klasyczna torusu $L=\tfrac12$ go nie da: w polach pomiaru $L$ rośnie do 0,52, a foton wymaga $\lvert L\rvert\ge\hbar$ (próg 3273 V/cm) [1410]. Spójny zatrzask $\chi$ ma każda para na swoim torusie 1S, więc nie tłumaczy on trwałości stanu: muonium ma go tak jak wodór, a rozpada się przez rozpad mionu. Gęstość kontaktu z orbity Keplera każdego cyklu, $\rho=1/(2L)$ względem gęstości Quigga–Rosnera, wynosi na złapanym torusie Langera 1,00007 (p-Ps) i 0,99991 (o-Ps), a na kole 0,50001 i 0,50219 (o-Ps na kole ma $J_r=0{,}0044$); tempo anihilacji zostaje importem #11, a torus Langera daje mu tylko pełną gęstość: $\tau$ p-Ps 125,152 ps (pomiar 125,142(27) ps, Al-Ramadhan i Gidley 1994) i o-Ps 142,059 ns (pomiar 142,037(26) ns, Vallery i in. 2003), na kole dwa razy dłuższe [1184, 1360].

| para (kanały) | spiny na rozecie | torus | faza $\chi$ na obieg / $2\pi$ | $R$ (start 0,95) | spójne | audyt |
|---|---|---|---|---|---|---|
| wodór ($F=0$ / $F=1$) | 1 (SPHI) | koło $L=1$ | $-0{,}000013$ | 1,1196 | tak | 1338, 1354 |
| muonium ($F=0$ / $F=1$) | 1 (SPHI) | koło $L=1$ | $-0{,}000013$ | 1,1196 | tak | 1355 |
| muonium bez SPHI | 0 | koło $L=1$ | $-0{,}5000$ | 1,1196 | nie | 1355 |
| Ps (o / p) | 2 (ciągły BMT) | koło $L=1$ | $-0{,}4956$ … $-0{,}5000$ | 1,1189 / 1,1190 | nie | 1335, 1354 |
| prawdziwe mionium (o / p) | 2 (ciągły BMT) | koło $L=1$ | $-0{,}5000$ | 1,1190 | nie | 1356 |
| Ps (o / p) | 2 (ciągły BMT) | elipsa Langera $L=\tfrac12$ | $-0{,}00003$ | 1,0795 / 1,0790 | tak | 1357 |
| wodór ($F=0$ / $F=1$) | 1 (SPHI) | elipsa Langera $L=\tfrac12$ | $+0{,}472$ / $+0{,}469$ | 1,1734 / 1,0911 | nie | 1357 |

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

- cel $2\pi n$ (zasada I) — dynamika daje przyciąganie do celu, nie sam cel [871, 872]; w przejrzanej literaturze (mechanika stochastyczna, SED, krople Coudera) całkowitość obrotu fazy ma odpowiedzi częściowe, a skala $\hbar$ jest zawsze parametrem [1366];
- poślizg $\pi$ na okres radialny — liczba z równania fali, przeniesienie do źródła wpisane [1018, 1178, 1180];
- $9/8$ i $\pi/C^2$ — warunkowo z orbit $L=|\kappa|$, bez przejścia do silnika [1125–1135, 1138];
- $\langle\mathbf S_1\cdot\mathbf S_2\rangle=+\tfrac14,-\tfrac34$ — długość spinu; $2/3$ kontaktu jest klasyczne [955, 1179];
- 2 wirtualnej anihilacji (tylko o-Ps) — QED [427, 1019];
- algebra kątowa reguły Q z długościami kwantowymi — tylko o-Ps $n=2$ [1222, 1238];
- reguła singletu $S=0$ — tylko p-Ps $2^1P_1$ [1211–1213];
- SPS, reguła $\Delta l$ i kształt stanu — zasada II [955, 981–984, 990].

Reguła Borna (zasada III) także nie wynika z pola: w prototypie dwuwymiarowym zwycięzca wśród modów startu odpowiada
Bornowi w 4 na 24 próbach [1054]. Chwili zdarzenia nie daje też ukryta faza: przesunięcie obu zegarów na starcie zmienia bieg tylko na poziomie zaokrąglenia (symetria U(1)), faza względna $\arg\langle\psi e^{-i\phi}\rangle$, którą widzi prowadzenie, zatrzaskuje się przy zerze dla każdej anomalii początkowej (16 startów Ps i 8 wodoru, każdy kanał osobno), a jednostajna w zespole jest tylko faza bezwzględna, której dynamika nie widzi [1376]. Czas życia $2p$ jest warunkowy (konstrukcja kopii), a postać prowadzenia P wybrał
autor [1116]. Prototyp jest płaski: pola $\psi$ i $\chi$ leżą na siatce w płaszczyźnie orbity, a tryb quasi-3D obraca je razem z płaszczyzną (pole współbieżne) i pomija przy tym fazę spinora wodoru bez ostrzeżenia (od wersji local1365 takie połączenie kończy się błędem [1365]). Przy spinie nachylonym o 60° płaszczyzna wodoru obraca się w czasie biegu o 8,9 rad (Ps o 1,8 rad), więc pole w układzie laboratoryjnym różniłoby się od współbieżnego; siatka 3D zajmuje 33 MB, ale zapis śladu kosztuje 21,4 raza więcej. Wymiar pól nie zmienia oceny przeniesienia do silnika [904, 1324, 1362]. Tempa anihilacji prototyp nie daje: dostarcza tylko pełną gęstość kontaktu na torusie Langera, a wierzchołek $\kappa=4\pi$, czynnik Ore–Powella i chwila rozpadu nie wynikają z klasycznej dynamiki ani w prototypie, ani w silniku [1360, 1363]. Reguła silnika zasilona gęstością kontaktu każdego cyklu daje czas życia zgodny z pomiarem tylko na elipsie Langera (p-Ps 125,178 i 125,145 ps, o-Ps 142,088 i 142,050 ns); na torusach dryfu kontakt jest mniejszy i pomiar je wyklucza, a strata wagi przed zatrzaskiem zależy od $U_0$ okna [1378]. Pomiar dopuszcza $L-\tfrac12$ w przedziale ok. $[-2{,}9,\,+1{,}4]\cdot10^{-4}$ (p-Ps) i $[-2{,}1,\,+1{,}5]\cdot10^{-4}$ (o-Ps); torus prototypu stoi po powolnym dryfie na $+1{,}2\cdot10^{-5}$ (o-Ps) i $-6{,}8\cdot10^{-5}$ (p-Ps), a po szybkim wychwycie libruje z amplitudą ok. $10^{-3}$ [1379]. Reszta nie zależy od $U_0$ w zakresie szesnastokrotnym ($10^{-6}$–$1{,}6\cdot10^{-5}$ Ha): nachylenie jest zgodne z zerem w obu kanałach, a różnica o-Ps − p-Ps wynosi $+8{,}000(30)\cdot10^{-5}$ przy każdym $U_0$; to własność torusu (warunku fazy ze spinem), więc pomiar czasu życia nie ogranicza $U_0$ [1381]. Obie części reszty są relatywistyczne: przy $C$ = 137, 194 i 274 różnica kanałów spełnia $C^2(d_{\rm o}-d_{\rm p})=1{,}51$–$1{,}54$, czyli wynosi $1{,}50(23)\,\alpha^2$, a część wspólna też maleje jak $1/C^2$; w granicy $C\to\infty$ torus Ps to dokładnie $L=\tfrac12$ w obu kanałach, a czy przesunięcie jest fizyką ponad import $\tau_1$, czy podwójnym liczeniem, pozostaje otwarte [1383]. To podwójne liczenie: import #11 ma w tempie pełny rząd $\alpha^2$ zależny od kanału (p-Ps $+10{,}36\,\alpha^2$, o-Ps $+2{,}93\,\alpha^2$), a przesunięcie torusu ($+2{,}36$ / $-0{,}65\,\alpha^2$, bez logarytmu $\ln\alpha^{-1}$) nie może go zastąpić, bo p-Ps odszedłby od pomiaru o $2{,}7\sigma$; czasy życia zostają z importu, a przesunięcie torusu jest własnością prototypu, nie przewidywaniem [1384]. Trwałość 1s rozstrzyga się więc w czterech krokach: próg blokady (wspólny dla par, ślepy na spin), wychwyt (ten sam dla par), wybór torusu (warunek stanu początkowego) i kanał rozpadu z zasady IV, który mają tylko pary cząstka–antycząstka tego samego rodzaju — wodór, antywodór i muonium są w modelu trwałe, Ps i prawdziwe mionium nie [1385].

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

- Bickel W. S., Goodman A. S., Phys. Rev. 148, 1 (1966) — czas życia 2p wodoru 1,600(4) ns.
- Fee M. S. i in., Phys. Rev. Lett. 70, 1397 (1993) — 1S–2S pozytonium.
- Fort E., Eddi A., Boudaoud A., Moukhtar J., Couder Y., PNAS 107, 17515 (2010).
- Gurung L. i in., Phys. Rev. Lett. 125, 073002 (2020) — $\nu_0$ pozytonium; Hagena D. i in., Phys. Rev. Lett. 71, 2887 (1993) — $\nu_1$; Sheldon R. E. i in., Phys. Rev. Lett. 131, 043001 (2023) — $\nu_2$.
- Hagley E. W., Pipkin F. M., Phys. Rev. Lett. 72, 1172 (1994) — $2P_{3/2}-2P_{1/2}$ wodoru.
- Ishida A. i in., Phys. Lett. B 734, 338 (2014); Ritter M. W. i in., Phys. Rev. A 30, 1331 (1984) — HFS 1S pozytonium.
- Jamet P., Drezet A., Chaos 31, 103120 (2021), arXiv:2106.08997.
- López Á. G., Valani R. N., „Megastable quantization in generalized pilot-wave hydrodynamics”, arXiv:2410.12849 (2024).
- Perrard S., Labousse M., Miskin M., Fort E., Couder Y., Nat. Commun. 5, 3219 (2014).
- Tambasco L. D., Harris D. M., Oza A. U., Rosales R. R., Bush J. W. M., Chaos 26, 103107 (2016).
- Dagan Y., Bush J. W. M., C. R. Mécanique 348, 555 (2020).
- Darrow D., Bush J. W. M., Symmetry 16, 149 (2024); Durey M., Bush J. W. M., Front. Phys. 8, 300 (2020).
