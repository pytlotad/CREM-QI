# Klasyczna elektrodynamika pozytonium i wodoru z czterema zasadami kwantowymi

**Tadeusz Sławomir Pytlos**

*Oprogramowanie i pełny zapis audytów: CREM-QI, <https://github.com/pytlotad/CREM-QI>
(model fizyczny: `Model.md`; audyty: `audits/2026-09-10-para-ortho-after-dipole-fix.txt`, dane:
`audits/data/section-NNN/`). Numery w nawiasach kwadratowych [NNN] odsyłają do audytów.*

---

## Streszczenie

Badamy, jak daleko relatywistyczna klasyczna elektrodynamika dwóch naładowanych cząstek
z momentami magnetycznymi odtwarza pomiary pozytonium (Ps) i wodoru, jeśli treść kwantową
ograniczyć do jawnie zadeklarowanego minimum. Dynamika obejmuje retardowane pola
Liénarda–Wiecherta, oddziaływanie dipol–dipol z członem kontaktowym, kowariantne pędy
spinowe, precesję BMT i promieniowanie rozłożone na mody klasycznego pola orbity. Treść
kwantowa to cztery zasady w kolejności postulatów mechaniki kwantowej: **(I) wartości**
(kwantowanie EBK z fazą Maslowa), **(II) elementy macierzowe** (korespondencja Borna w
punkcie środkowym z jednym członem porządku), **(III) prawdopodobieństwa** (reguła Borna)
i **(IV) punkt $r=0$** (gęstość kontaktu oraz liczby QED z literatury). Żaden parametr nie
jest dopasowany do danych; wejściami są $\alpha$, masy, zmierzone momenty magnetyczne i
czynniki $g$. Model daje czasy życia p-Ps i o-Ps do $1{,}5\cdot10^{-4}$ i $6\cdot10^{-5}$,
rozszczepienie nadsubtelne 1s Ps do $6\cdot10^{-5}$, strukturę $n=2$ Ps do 5 MHz (od importu przesunięcia Lamba Ps [720]), przesunięcie Lamba wodoru do 0,5 MHz i 1S–2S wodoru do 4 MHz (import [721]),
strukturę subtelną i nadsubtelną $2P$ wodoru oraz czynnik $g$ elektronu związanego
w granicach niepewności pomiarów. Granice są nazwane: tempo E1 stanów $p$ (2p wodoru
$+4{,}7\,\%$, $\sim19\sigma$; od [734] tempo E1 z fali EBK: $1{,}608$ ns, $+2{,}1\sigma$), przesunięcie Lamba tylko jako import liczb QED i skład stanów własnych
w polu pośrednim, którego żadna z sześciu sprawdzonych dróg klasycznych nie odtwarza.

---

## 1. Wstęp

Klasyczny atom wodoru jest niestabilny. Promieniuje i kolapsuje w czasie rzędu
$10^{-11}$ s, nie ma dyskretnego widma ani reguł wyboru. Znane jest też, gdzie klasyce
brakuje treści: w fazie de Broglie'a, która daje warunek kwantowania, w
nieprzemienności, która daje elementy macierzowe, i w regule Borna. Mniej znane jest,
**ile z obserwowanych liczb** daje sama klasyczna elektrodynamika, gdy te braki uzupełni
się możliwie oszczędnie i każde uzupełnienie nazwie.

Tę ilość mierzymy. Model łączy pełną relatywistyczną dynamikę dwóch ciał z momentami
magnetycznymi z czterema zasadami kwantowymi. Każdą sprawdzamy pod kątem tego, czy da się
ją wyprowadzić z dynamiki. Wynikiem są zarówno liczby zgodne z pomiarem, jak i wyniki
negatywne: miejsca, w których klasyka zawodzi w sposób mierzalny, z oszacowaną skalą.
Porównujemy się z pomiarami. Wyjątkiem są tempa E1 wodoru: wzór Gordona jest tam ścisły
do $\alpha^2$, a stare pomiary metodą folii odbiegają od niego o $\sim9\,\%$ [616].

---

## 2. Dynamika klasyczna

### 2.1. Skale

Cząstka $i$ ma masę $m_i$, ładunek $q_i$ i moment magnetyczny
$\boldsymbol\mu_i=(g_i/2)\,(q_i/2m_i)\,\mathbf S_i$ o długości ze zmierzonego $g_i$.
Dla pary o masie zredukowanej $\mu$:

$$
k=\alpha\hbar c,\qquad a=\frac{\hbar^2}{\mu k},\qquad B=\frac{k}{2a},\qquad
\omega_n=\frac{2B}{\hbar n^3},\qquad E=-\frac{B\hbar^2}{J^2},
$$

gdzie $J=J_r+L$ jest głównym działaniem Delaunaya, a mimośród spełnia
$e^2=1-(L/J)^2$. Moment magnetyczny jest pętlą prądu o najmniejszym promieniu
$R=\hbar/(m c)$, przy którym ładunek $e$ niesie $\mu$ z prędkością nie większą niż $c$.
Pole dipola jest rozmyte profilem Plummera o długości $\varepsilon=0{,}967\,r^*$, gdzie
$r^*=\mu/(ec)$ (dla e⁺e⁻ $r^*=193$ fm, $a=105{,}8$ pm). Długość $\varepsilon$ nie jest
dopasowana: profil ma tę samą wagę kontaktową co jednorodny dysk pętli.

### 2.2. Ruch ładunków

Pędy są relatywistyczne, $\mathbf p_i=\gamma_i m_i\mathbf v_i$. Pole cząstki $j$ to pole
Liénarda–Wiecherta w chwili opóźnionej:

$$
\mathbf E_j=\frac{q_j}{4\pi\varepsilon_0}\left[\frac{(\hat{\mathbf n}-\boldsymbol\beta)(1-\beta^2)}{\kappa^3R^2}
+\frac{\hat{\mathbf n}\times\big((\hat{\mathbf n}-\boldsymbol\beta)\times\dot{\boldsymbol\beta}\big)}{c\,\kappa^3R}\right]_{\rm ret},
\qquad \mathbf B_j=\frac{\hat{\mathbf n}\times\mathbf E_j}{c},\qquad \kappa=1-\hat{\mathbf n}\cdot\boldsymbol\beta ,
$$

a siła to $\mathbf F_i=q_i(\mathbf E_j+\mathbf v_i\times\mathbf B_j)$. Wszystko jest
dokładne we wszystkich rzędach $v/c$.

### 2.3. Ruch i siły momentów

Moment partnera daje rozmyte pole dipola z członem magnetyzacji, tak że
$\nabla\cdot\mathbf B=0$; daleko

$$
U_{dd}=\frac{\mu_0}{4\pi r^3}\Big[\boldsymbol\mu_1\cdot\boldsymbol\mu_2-3(\boldsymbol\mu_1\cdot\hat{\mathbf r})(\boldsymbol\mu_2\cdot\hat{\mathbf r})\Big]
-\frac{2\mu_0}{3}\,\boldsymbol\mu_1\cdot\boldsymbol\mu_2\,\delta^3(\mathbf r).
$$

Siła na moment zawiera gradient energii oraz tempo pędu ukrytego. W postaci kowariantnej
[570] pędy spinowe to $p'^{\mu}_{\rm hid}=\mathbf m_0\times\mathbf E'/c^2$ oraz człon
typu Tulczyjewa $p'_T=q(\mathbf E'\times\mathbf S_0)/(mc^2)$, gdzie
$\mathbf E'=\gamma(\mathbf E+\mathbf v\times\mathbf B)-\tfrac{\gamma^2}{\gamma+1}(\mathbf v\cdot\mathbf E)\mathbf v/c^2$
jest polem w układzie spoczynkowym. Pędy te są transformowane jak czterowektory, a siła
to $-dp^\mu/d\tau$ rzutowane prostopadle do $u$. Sektor dipolowy jest kowariantny do
$4\cdot10^{-5}$, a moment siły zgodny z precesją do $6\cdot10^{-4}$.

Spiny precesują zgodnie z równaniem BMT:

$$
\frac{d\mathbf S}{dt}=\frac{q}{m}\,\mathbf S\times\left[\Big(\frac g2-1+\frac1\gamma\Big)\mathbf B
-\Big(\frac g2-1\Big)\frac{\gamma}{\gamma+1}(\boldsymbol\beta\cdot\mathbf B)\boldsymbol\beta
-\Big(\frac g2-\frac{\gamma}{\gamma+1}\Big)\frac{\boldsymbol\beta\times\mathbf E}{c}\right].
$$

W estymatorze sekularnym (torze produkcyjnym) ruch jest uśredniany po orbicie. Precesja
zgadza się wtedy człon po członie z klasycznym hamiltonianem Breita–Pauliego rzędu
$1/c^2$ [467], na przykład dla spinu–orbity

$$
\boldsymbol\Omega_{SO,i}=\frac{k}{c^2}\left[\frac{g_i-1}{2m_i^2}+\frac{g_i}{2m_1m_2}\right]\langle r^{-3}\rangle\,\mathbf L .
$$

Na ścieżce mechanicznej siły ładunek–moment z sumą chwilową wynikają z dwóch lagranżjanów liniowych
w prędkości [706]:

$$
L_{q\mu}=q(\mathbf v_q-\mathbf v_\mu)\cdot\mathbf A_\mu,\qquad
L_T=-\boldsymbol\omega_T\cdot\mathbf S_p=\frac{k\,q_oq_p}{2m_pc^2}\,
\mathbf v_p\cdot\frac{\mathbf d\times\mathbf S_p}{d^3},
$$

gdzie $\mathbf A_\mu=(\mu_0/4\pi)\,\boldsymbol\mu\times\mathbf d/d^3$, a $L_T$ to odrzut precesji
Thomasa z wagami Barkera–O'Connella. Oba lagranżjany wchodzą do pędu kanonicznego, a nie do energii.
Energia ładunek–moment $U_{qd}=-\mathbf p\cdot\mathbf E$ jest jednorodna stopnia 1 w prędkościach i
do energii zachowanej sumy chwilowej nie należy [145, 708]. W sumie opóźnionej pędy spinowe są
czterowektorami [570]. Ta suma liczy prędkość mechaniczną bez nich, więc $U_{qd}$ wraca w jej energii
zachowanej [708]. Obie postacie dają tę samą orbitę wiekową: precesja peryapsu wodoru i antywodoru
zgadza się do $4\cdot10^{-4}$ [707]. Poziom $n=\sqrt{Ry/|E|}$, od którego zależą tempa i
okno drabiny ścieżki mechanicznej, silnik czyta z energii zachowanej całkowanej sumy: z $U_{qd}$ o wadze 0
przy sumie chwilowej i 1 przy opóźnionej, jak w księdze energii. Przebiegi regresji są przy tym identyczne
bajt w bajt, a walidacja daje 72/72 [719].

### 2.4. Promieniowanie

Dipol pary $\mathbf d=q_{\rm ef}\mathbf r$ rozkłada się na harmoniczne orbity Keplera:

$$
x+iy=\sum_{s\ge1}\Big(c_{s,+}\,e^{-is\Omega t}+c_{s,-}\,e^{+is\Omega t}\Big),\qquad
P_{s,\pm}=\frac{q_{\rm ef}^2(s\Omega)^4|c_{s,\pm}|^2}{6\pi\varepsilon_0c^3}.
$$

Mod współbieżny ($+$) niesie $L_z/E=+1/(s\Omega)$, a przeciwbieżny ($-$) $-1/(s\Omega)$.
Uśredniony po orbicie moment siły reakcji promieniowania spełnia w każdym punkcie
$\mathbf r\times\dot{\mathbf a}=-\mathbf L/r^3$ [597]. Moment pędu nigdy więc nie zmienia
kierunku, a mod współbieżny niesie 95–98 % momentu siły [598]. Klasycznie orbita
promieniuje w sposób ciągły i kolapsuje. Dyskretność wprowadzają dopiero zasady z
sekcji 3.

### 2.5. Tryb fotonowy

W trybie produkcyjnym ciągła reakcja Landaua–Lifszyca jest zastąpiona procesem
punktowym. Orbita porusza się zachowawczo, a foton jest emitowany w chwili, gdy
skumulowany hazard przekroczy próg $\mathrm{Exp}(1)$:

$$
\lambda(t)=\sum_{s,\pm}\frac{P_{s,\pm}}{\hbar\,s\Omega},\qquad
\int_{t_0}^{t_\gamma}\lambda\,dt=\xi,\quad \xi\sim\mathrm{Exp}(1).
$$

Mod $(s,m)$ jest losowany z wagą proporcjonalną do liczby jego kwantów. Emisja zabiera
$\Delta n=\min(s,\lfloor n-1\rfloor)$ kwantów głównego działania $J$ i $\hbar$ momentu
pędu wzdłuż osi orbity. Ponieważ $E$ zależy tylko od $J$, energia orbity zmienia się o
całkę wzdłuż krzywej działania, przy dowolnym mimośrodzie (reguła działania):

$$
\Delta=\int_{J-\Delta n\,\hbar}^{J}\omega(J')\,dJ'=B\Big[\frac{1}{(n-\Delta n)^2}-\frac1{n^2}\Big],\qquad
\mathbf L'=\mathbf L-\hbar\hat{\mathbf L}.
$$

Przy $|\mathbf L|\ge\hbar$ działanie radialne jest zachowane, $\Delta J_r=0$, jak w
kwantowej kaskadzie yrast. Orbita traci dokładnie $\Delta$, a odrzut pary o energii
$W=Mc^2+\mu E$ zmniejsza energię fotonu:

$$
E_\gamma=\Delta-\frac{\Delta^2}{2W},\qquad \mathbf P_{\rm odrz}=-\frac{E_\gamma}{c}\,\hat{\mathbf k}.
$$

Klasyczne $E_\gamma=\hbar\omega$ jest granicą tej reguły dla małego skoku. Kierunek
fotonu względem $\hat{\mathbf L}$ ma rozkład pola dalekiego obracającego się dipola:

$$
\frac{dP}{d\Omega}\propto1+\cos^2\theta,\qquad
P(h=+1)=\frac{(1+\cos\theta)^2}{2(1+\cos^2\theta)} .
$$

Orbita końcowa musi istnieć ($e^2\ge0$, czyli $E'\ge-B(\hbar/L')^2$). Foton, który nie
spełnia tego warunku, jest odrzucany, a nie przycinany, bo przycięcie złamałoby
całkowite $\Delta J$. Kanał emisji jest zamknięty, gdy $n<2$ albo gdy $L'>(n-1)\hbar$.
Przejścia $\Delta l=+1$ i wychwyt działają tak samo, z modem przeciwbieżnym.

Foton spełnia algebrę spinu 1 [M-WB] w dwóch miejscach. Jego polaryzacja
$\boldsymbol\varepsilon$, poprzeczna część $(\mathbf e_1+im\,\mathbf e_2)/\sqrt2$, jest stanem spinu 1 [644]. Zabierany
moment pędu $m\hbar$ na osi $\hat{\mathbf L}$ (w polu na osi $\hat{\mathbf B}$, z $m=\Delta m$ [504]) to rzut $m_S\hbar$.
$\hbar$ jest rzutem, nie długością. Odpowiednikiem $S^2=2\hbar^2$ w języku modelu jest długość reguły Q
$\tfrac32\hbar$. Ta długość działa przy wyborze kanału (trójkąt z $L_{ph}=\tfrac32\hbar$ dla E1 i $\tfrac52\hbar$ dla E2,
zero różnic od QM [598]), ale nie w rozgałęzieniu $J$. Tam foton jako wektor na stożku trójkąta dopuszcza $\Delta J=2$
i odbiega od 6j o 0,15–0,26, a sam rzut wzdłuż $\hat{\mathbf L}$ daje 0,002 (wodór) i 0,028 (Ps) [611, 725]. Rozgałęzienie nadsubtelne $F'$ stanu 1s wodoru po fotonie $2p\to1s$ też nie wynika z geometrii klasycznych spinów (próg kąta daje 2/64 zamiast ~1/4 [739]); od [740] $F'$ jest losowane z wagą 6j, jak $J'$ trypletu Ps [631], . Od [741] basen $F$ stanu 2p jest etykietą trzymaną przez księgę poziomu (klasyczna precesja przenosi kierunki spinów przez granicę basenu), i w 64 kaskadach wychodzi 0/8, 5/19, 8/16, 0/21 wobec 0, 1/3, 2/3, 0, a każda linia jest składową $F$.

Dynamika z §2.2–2.5 jest niezmiennicza względem C i P z dokładnością do bitu. Obraz stanu
przygotowanego pod C (antycząstki, $\boldsymbol\mu\to-\boldsymbol\mu$, $\mathbf B\to-\mathbf B$) i pod P
($\mathbf r,\mathbf v\to-\mathbf r,-\mathbf v$) daje identyczny przebieg, także dla antywodoru. Losowania
kierunku fotonu i stanu własnego pola są symetryczne w rozkładzie, choć nie punktowo [623].

---

## 3. Cztery zasady kwantowe

Treść kwantowa modelu to cztery zasady. Każdy element jest zapisany jednym wierszem,
wraz z audytem, który go ustalił albo sprawdził.

### Zasada I — wartości (kwantowanie EBK z fazą Maslowa)

Treść zasady: fala niesie fazę $S/\hbar$, $S=\oint\mathbf p\cdot d\mathbf q$ (z potencjałem), i skok
$-\pi/2$ w każdym punkcie zwrotnym. Suma fal po kolejnych obiegach, $\sum_N e^{iN\Phi}$, znosi się,
chyba że $\Phi=2\pi k$: wartości działania to maksima tej interferencji (Keller; Gutzwiller).
Importem jest sama faza i skok Maslowa; liczba całkowita i połówka są ich wnioskiem (§5.1) [627].
Audyty 723–730 policzyły to na orbitach i spinach: kaustyki $r$ dają $J_r=(n_r+\tfrac12)\hbar$, kaustyki $\vartheta$
nachylonej płaszczyzny — długość Langera $L=(l+\tfrac12)\hbar$, precesja węzła — $L_z=m\hbar$, faza spinu — trójkąt $J$,
a w reprezentacji Schwingera (spin = para oscylatorów) ten sam skok daje długość spinu $S+\tfrac12$ i parzystość trójkąta
(singlet $\tfrac12$, tryplet $\tfrac32$) [723, 726–730]. Fazę zasady I da się wyprowadzić. Równanie pola ruchu względnego samo daje skok Maslowa: jego widmo (różnice skończone, bez wzoru na
$E_n$) przy klasycznym działaniu radialnym daje $J_r=n_r+\tfrac12$ do $4\cdot10^{-8}$, a w 3D wymaga długości Langera $L=l+\tfrac12$
(z $\sqrt{l(l+1)}$ odchylenie 0,035–0,174); tam, gdzie EBK nie jest ścisłe, reszta to $10^{-3}$ i maleje z $n_r$ [743, 748]. Przez retardowane
pole pamięci ta faza przechodzi dynamicznie do źródła: poślizg fazy źródła wynosi $-3{,}103$ rad na okres radialny (do $-\pi$ przy
silniejszym dostrajaniu) [744, 748]; jedynym wyjątkiem jest orbita radialna $L=0$, na której mody $\pm m$ tworzą wzdłuż toru falę stojącą i wygrywają z własnym modem [749]. Gdy orbita traci energię klasycznie (reakcja promienista), pole samo przechodzi między modami, ale nie przenosi orbity na nowy torus EBK — „lądowanie” po skoku zostaje importem [750]. Sprzężone z polem EM w przybliżeniu dipolowym pole promieniuje tylko dudnieniem dwóch modów: częstość linii to różnica ich energii (10,19872 eV dla 2p → 1s wodoru, bez importu częstości), tempo to reguła Fermiego ($\tau(2p)$ 1,59620 ns wobec pomiaru 1,600(4) ns), a ziarno emisji daje źródło na orbicie; zanik jest jednak logistyczny, nie wykładniczy, więc statystyka skoków (zasada III) zostaje [751]; w silniku energia fotonu jest odtąd zapisana jako ta różnica energii modów (zmiana opisowa, liczby bez zmian) [752]. Przeniesienie losowości do klasycznego pola próżni (widmo $\hbar\omega/2$, każdy bieg deterministyczny) nie działa: zanik z 2p zaczyna się od połowy tempa, stan 1s jest wzbudzany do tej samej równowagi (~0,66), a chwile emisji nie są wykładnicze — klasyczny szum działa jak promieniowanie cieplne, nie jak próżnia QED [753]. Z polem jako operatorem (trajektorie bohmowskie konfiguracji pola) statystyka zespołu jest kwantowa, a stan podstawowy stabilny, ale pojedynczy bieg nie zawiera skoku: prawdopodobieństwo emisji rośnie w nim płynnie, a chwila emisji pojawia się dopiero przy detektorze [754]. Z idealnym detektorem pojedynczy bieg ma skok (gałęzie się rozdzielają), statystyka rejestracji jest kwantowa, a chwila skoku jest funkcją początkowej konfiguracji wskaźnika i pola; ogon chwil jest bez pamięci — zasada III jest w tym obrazie skutkiem pomiaru, a nie dynamiki CREM [755]. W silniku foton zabiera całkowite kwanty działania i zachowuje części ułamkowe $n$ i $L$, więc sam nie wybiera torusa; robi to wyłącznie zatrzask fali przed fotonem — zasady I i III są rozdzielnymi importami [756]. Zatrzask nie wynika też z pola z przejęciem fazy: źródło kopiujące fazę pola pamięci nie czuje niedopasowania fazy, więc praca pola nad orbitą ma stały znak i nie ma punktu stałego przy EBK — przejęcie fazy Maslowa i wybór torusa wykluczają się [757]. Skan siły przejmowania fazy potwierdza to dla każdej wartości: poślizg przechodzi do $-\pi$ ostro, a zmiana znaku pracy przy EBK występuje tylko przed tym przejściem [758]. Źródło o dynamice solitonu (faza zmieniana przez amplitudę) tego nie zmienia: zmiana znaku pracy przy EBK pojawia się tylko na gałęzi bez Maslowa [759]. Ta gałąź nie jest torusem z inną „połówką”: poślizg zmienia się na niej ciągle z $J_r$, a zera pracy nie spełniają samouzgodnienia z fazą modu i nie powtarzają się z okresem 1 [760]. Precesja spinu (AC + Thomas) na torusie EBK daje strukturę subtelną 2P dokładnie (wodór 10 968,69 wobec 10 969,045 MHz, stała LS o-Ps do 5·10⁻⁵), ale tylko z $\langle r^{-3}\rangle$ fali — orbita EBK daje 8/9; basen $F$ utrzymuje się w precesji dynamicznie, a faza spinowa na okres ($2{,}4\cdot10^{-5}\pi$) jest za mała, by nieść fazę Maslowa orbity [761]. Z falą zasady I w rzędzie $\hbar^2$ (iteracja Schwarza) $\langle r^{-3}\rangle$ zgadza się z QM do $10^{-5}$–$10^{-6}$, a precesja daje 2P$_{3/2}$ − 2P$_{1/2}$ wodoru 10 967,97 MHz wobec zmierzonych 10 969,045 MHz i stałą LS o-Ps do $10^{-4}$ — część spin–orbita struktury subtelnej wynika z zasady I i BMT, bez Sommerfelda [762]. Wstawiona do silnika jako opcja, część LS z precesji daje 10 967,97 MHz — o 0,74 MHz dalej od pomiaru niż Sommerfeld, z powodu resztkowego błędu $\langle r^{-3}\rangle$ fali; domyślna ścieżka zostaje bez zmian [763]. Druga iteracja Schwarza (rząd $\hbar^4$), policzona z wyciętymi oknami wokół punktów zwrotnych (metoda dobrana po fakcie), daje $\langle r^{-3}\rangle$ do $\sim2\cdot10^{-6}$ i 2P$_{3/2}$ − 2P$_{1/2}$ 10 968,72 MHz — równe Sommerfeldowi do 0,01 MHz; reszta wobec pomiaru (−0,33 MHz) to — jak wykazał rozkład teorii — brakujący człon α² Diraca, a nie QED [764, 807]. Powtórzona z prerejestracją dla wszystkich 28 stanów n = 2–8 metoda jest stabilna i daje rozszczepienia równe Sommerfeldowi do 0,013 MHz, ale kontrola metody dla 5p–8p przekracza ustalony próg, więc tablica nie została podstawiona do silnika [765]. Błąd tej kontroli okazał się efektem kroku siatki (przy dwukrotnie gęstszej siatce mieści się w progu), natomiast resztka stanów p, około $2\cdot10^{-6}$, nie pochodzi z siatki, odcięcia ani skali fazy i pozostaje niewyjaśniona [766]. Na gęstszej siatce tablica 28 stanów spełnia wszystkie ustalone wcześniej kryteria, a rozszczepienie $2P_{3/2}-2P_{1/2}$ wodoru z precesji wynosi 10 968,715 MHz, o 0,010 MHz więcej niż w zwykłym wzorze Sommerfelda silnika i o 0,330 MHz mniej niż w pomiarze [767]. Wstawiona do opcji silnika (domyślna ścieżka bez zmian) tablica ta usuwa błąd fali rzędu $\hbar^2$, więc precesja staje się równoważna wzorowi Sommerfelda w granicach niepewności pomiaru, ale domyślnym opisem pozostaje import [768]. Rozdzielenie ról fazy źródła na sztywny zegar i licznik punktów zwrotnych przywraca rezonans źródła z modem, lecz praca pola nie zmienia znaku przy torusach EBK i orbity spoza nich nie są przyciągane, więc wybór torusa pozostaje założeniem [769]. Gdy orbita nie ma własnych działań i czyta torus z obsadzeń pola, które sama napędza, nawet czysty mod nie utrzymuje swojego torusa: liniowe pole ze źródłem punktowym rozmywa się na wiele modów i wszystkie starty kończą w jednym nieskwantowanym stanie [770]. Przy dziesięciokrotnie i stukrotnie węższym rezonansie wstępne kryteria nadal nie są spełnione, ale w biegach zbieżnych przy najwęższym rezonansie układ w 11 z 13 startów sam staje się jednomodowy i kończy na torusie EBK, a bez licznika punktów zwrotnych nie; który mod wygrywa, nie zależy prosto od startu, więc wynik wymaga potwierdzenia [771]. Na czterdziestu losowych startach wstępne kryteria znów nie są spełnione, bo część biegów nie zdążyła się ustalić, a kontrola nie ustala się nigdy; wśród biegów ustalonych 85% kończy na torusie EBK, zwykle innym niż mody startu, a bez licznika punktów zwrotnych żaden [772]. Rozstrzygające powtórzenie na nowych startach i dłuższych biegach potwierdza tę preferencję (na torusie EBK kończy 24 z 40 startów, w kontroli 0 z 20), ale ujawnia też atraktory spoza torusów EBK, więc wybór torusa nadal pozostaje założeniem [773]. Przy trzykrotnie węższym rezonansie na tych samych startach jednomodowo na torusie EBK kończy 37 z 40 startów, a bez licznika żaden; wstępny próg nie został osiągnięty tylko dlatego, że część biegów nie zdążyła się ustalić, a powłoka jest przy tym ustalana wyraźnie ostrzej niż podpowłoka [774]. Podpowłoka nie pochodzi jednak z wolnej precesji orbity: zmiana szybkości precesji trzydziestokrotnie nie zmienia trafności $L$, a powłokę i podpowłokę wybiera naraz rywalizacja modów pola — zwycięża cały mod $(n_r,m)$, więc różnica ostrości z [774] się nie powtarza [775]. Który mod zwycięży, nie wynika z rezonansu źródła na torusie startowym (widmo napędu wskazuje zwycięzcę w 29% przypadków, prosta bliskość torusa startowego w 44%), więc wybór zapada w trakcie dynamiki, a nie na starcie [776]. Zapada wcześnie i w samym polu: zwycięski mod obejmuje prowadzenie przy wadze około 0,3, gdy orbita jest jeszcze daleko od jego torusa, i dopiero później przejmuje pole i przyciąga orbitę [777]. Prowadzenie obejmuje ten mod, który źródło na bieżącym torusie pompuje najsilniej (85% trafień tuż przed decyzją wobec 69% dla samej bliskości torusa), więc wybór jest lokalną pętlą rezonansu między orbitą a polem; dlaczego jej punkty stałe to torusy EBK, pozostaje otwarte [778]. Rezonans ten daje się zapisać wzorem: faza napędu modu na okres jest na zamrożonym torusie jawną funkcją działań, a jej jedynym punktem stacjonarnym jest torus EBK tego modu, na którym licznik punktów zwrotnych nadaje jej wartość zero (bez licznika $\pi$); wynik ten uzyskano jednak po fakcie, bo prerejestrowane testy nie przeszły z powodu źle zapisanego okna widma, więc wybór torusa pozostaje założeniem do nowego testu [779]. Seria wcześniejszych niepowodzeń wynikała głównie ze skali: przy rosnącej dobroci rezonansu układ coraz częściej kończy jednomodowo na torusie EBK (8, 18 i 19 na 20 startów), a przesunięcia od torusa prawie znikają; stosunek rozszczepienia podpowłok do szerokości rezonansu decyduje o tym, czy wybór następuje, ale nie o tym, która podpowłoka wygrywa [780]. Klasyczna reakcja promienista orbity, odbierana polu, nie niszczy wyboru torusa w skali fizycznej (19 z 20 startów), a stan podstawowy pozostaje stabilny, bo poniżej niego nie ma modu, któremu pole mogłoby oddać energię; kaskada nie przechodzi jednak przez kolejne torusy EBK: moc Larmora $\propto a^2$ karze orbity mimośrodowe, więc stany $m=0$ spadają najszybciej i wprost do stanu podstawowego, odwrotnie niż w przyrodzie, gdzie stan 2s jest metastabilny — regułę wyboru może dać dopiero promieniowanie dudnienia modów pola [781]. Promieniowanie dipola samego pola daje regułę wyboru $\Delta m=\pm1$ i dokładne tempo Fermiego, a stan podstawowy i wybór torusa pozostają stabilne, ale stany wzbudzone na torusach EBK przestają zanikać: czysty mod nie ma dudnienia, a zarodek niższego modu wygasza szerokość rezonansu, którą prototyp przyjmuje niezależnie od promieniowania — w przyrodzie szerokość poziomu jest jego tempem promienistym [782]. Gdy jednak każdy mod dostaje własną szerokość promienistą $\Gamma_n=\sum_f\Gamma_F(n\to f)$, kaskada się odwraca: amplituda modu napędzanego przez cząstkę rośnie jak napęd$/\Gamma_n$, więc pole wybiera mod najwęższy, najdłużej żyjący i położony wyżej, a zejście z regułą $|\Delta m|=1$ (jak 3d → 2p → 1s) pojawia się tylko bez żadnego tłumienia, przy polu rosnącym bez granic — brakuje bilansu energii pola i cząstki [783]. Po zamknięciu bilansu stałą normą pola zejście ma dokładnie tempo Fermiego i regułę $|\Delta m|=1$, ale obejmuje tylko najniższe stany, startuje logistycznie z ziarna jak w teorii półklasycznej, a wybór torusa znika — w prototypie był atraktorem dysypatywnym, wymagającym tłumienia szybszego niż zanik, podczas gdy zanik promienisty wymaga tłumienia wolniejszego [784]. Na ścieżce mechanicznej silnika zegar cząstki liczy główne działanie $J$, gdy odczytać go jako falę w układzie środka masy: czas własny na cząstce daje dokładnie połowę ($mc^2d\tau=\gamma mc^2dt-p\cdot dx$), a udział każdej cząstki to $m_j/M$ — obie dwójki znane z wcześniejszych audytów są sprawą miejsca odczytu, nie częstości zegara [786]. Cząstka mija grzbiety własnej fali z częstotliwością dudnienia $2T/h$, co na obieg daje $J/h=n$ grzbietów, a średnio $n f_{\rm orb}$ z $f_{\rm orb}(n)=2|E_n|/(nh)$; dla $n=1$ fala ruchu względnego dudni więc dokładnie z częstotliwością obiegu wokół środka masy (z pomiaru 1S–2S: wodór $6{,}576\cdot10^{15}$ Hz, pozytonium $3{,}290\cdot10^{15}$ Hz, stosunek zgodny z masą zredukowaną do $10^{-4}$), a fala jednego elektronu w pozytonium niesie tylko połowę [786]. Foton na ścieżce mechanicznej może być wyzwalany deterministycznie progiem $\theta=-\ln(M/2\pi)$ z anomalii średniej orbity w chwili poprzedniego fotonu: zanik pozostaje wykładniczy z czasem życia reguł (Ps 2P $3{,}24\pm0{,}32$ ns wobec $3{,}19$ ns), a losowość przenosi się w całości do przygotowania stanu [787]. Zasada I ma więc postać zwięzłą z jasnym podziałem ról: ruch liczy fazę $J=\sum_i\oint\mathbf p_i\cdot d\mathbf x_i$, zasada I jest więzem na nią (całkowita liczba grzbietów na obieg, połówki Maslowa), a nie siłą, a foton zabiera jeden grzbiet; struktura subtelna to precesja orbity przeliczona przez ten więz ($dJ_r=T\,dE-\Delta\varphi\,dL$), co daje dla Ps $2^3P_J$ wartości $-1819{,}36$ i $+1428{,}55$ MHz wobec $-1820{,}57$ i $+1429{,}42$ MHz wyliczonych dla stanu startu ze stałych $a$, $b$ zmierzonego multipletu z czynnikiem $8/9$ klasycznego $\langle r^{-3}\rangle$ (nie są to linie pomiaru) [701, 711, 767, 788, 790]. Para kanoniczna sumy opóźnionej to para sumy chwilowej uzupełniona pędem Thomasa ($J+J_q+J_{Th}+J_T$, bez pędu ukrytego), co potwierdzają nowe ziarna i układy (Ps $2^3P_J$ zgodne z $8/9$ multipletu do $2\cdot10^{-4}$), a mechanika daje tempo precesji spinu leptonu równe $8/9$ przedziału 2P wodoru (9762–9781 MHz wobec $8/9\times10\,969{,}045$ MHz), przy czym brakujące $9/8=(l+\tfrac12)^2/(l(l+1))$ odpowiada zastąpieniu pochodnej po $L$ różnicą o $\hbar$ [789]. Zastąpienie pochodnej po $L$ różnicą między sąsiednimi torusami ($\Omega_{\rm obs}=F(l)-F(l+1)$, $F=L\Omega$) w prerejestrowanym teście nie przeszło (2P $0{,}984$–$0{,}987$ pomiaru), ale przyczyną był zbyt rzadki krok całkowania: przy zbieżnym kroku reguła daje $0{,}998\times9/8$ i 2P $10\,926{,}60$ MHz wobec zmierzonych $10\,969{,}045$ MHz, co wymaga jeszcze prerejestrowanego potwierdzenia [790]. Prerejestrowane powtórzenie przy zbieżnym kroku, na nowych ziarnach i ze stanami 3p i 3d, tego nie potwierdziło: reguła daje $0{,}986$–$0{,}999\times9/8$ dla 2p i 2P $0{,}982$–$0{,}998$ pomiaru, a rozrzut pochodzi z najbardziej mimośrodowego torusu $L=1$, na którym tempo precesji zależy od ziarna i kanału o 1–2 % z przyczyny jeszcze nieznanej, więc import Borna $9/8$ zostaje [791]. Diagnostyka tego rozrzutu pokazała, że nie pochodzi on z precesji, tylko z orbity: spin działa na orbitę i przy jednym znaku $\mathbf L\cdot\mathbf S$ torus traci od $0{,}8$ do $1{,}3$ % energii wiązania, a ponieważ $\Omega\propto|E|^{3/2}$, tempo spada; bez sił od momentów luka między kanałami maleje z $1{,}9$ do $0{,}35$ % [792]. Na orbitach, na które spiny nie działają, reguła różnicowa daje przedział $2P$ wodoru $10\,885$–$10\,943$ MHz, czyli $0{,}992$–$0{,}998$ pomiaru, i czynnik $9/8$ dla $2p$ i $3d$ z dokładnością $1$ %, ale dla $3p$ wypada o około $1$ % za nisko, bo tempo na najbardziej mimośrodowym torusie ($e=0{,}94$) jest zaniżone o $0{,}7$ %; dryf energii przy siłach od momentów jest w większości numeryczny, a rozstrojenie kanałów o $1{,}4$ % — rzeczywiste [793]. Niedobór na wydłużonym torusie okazał się błędem przygotowania stanu: start z prędkością keplerowską w dynamice relatywistycznej leży o $\tfrac38 m v_p^4/c^2$ nad torusem, dla $n=3$, $L=1$ o $0{,}5$ % energii wiązania; po starcie na torusie Sommerfelda reguła różnicowa przechodzi dla $2p$, $3p$ i $3d$ w $1$ %, a przedział $2P$ wynosi $0{,}993$–$0{,}998$ pomiaru [794]. Ten sam start na torusie relatywistycznym jest od audytu 795 domyślny w produkcji: reguła różnicowa daje bez przełącznika $2P = 10\,892$–$10\,950$ MHz ($0{,}993$–$0{,}998$ pomiaru), czasy życia p-Ps i o-Ps nie zmieniają się, a na torusach kołowych jednociałowy cel $E_S$ chybia energię dwuciałowego silnika o $-\tfrac74\,\nu\alpha^2/n^2$, gdzie $\nu = m_1 m_2/M^2$ [795]. Reszta ta wynika z hamiltonianu silnika: człon Darwina zwiększa kanoniczny moment pędu o czynnik $1+\nu\alpha^2 a/r$, a energia torusa wynosi $E_S-\nu\mu c^2\alpha^4/(8n^4)$; start na tak określonym torusie trafia w energię do $5\cdot10^{-10}$ także na orbitach kołowych, a reguła spin–orbita wodoru zmienia się o $10^{-7}$ [796]. Pomiar precesji z siłami od momentów na poprawionym starcie trafia średnio w rozszczepienie 2P wodoru (10 970,39 MHz wobec zmierzonych 10 969,045(15) MHz), lecz poszczególne biegi różnią się o całkowite wielokrotności odwrotności liczby obiegów w oknie: okno kończące się w peryapsie łapie albo gubi ostatni kop precesji, więc rozrzut, luka wodór–antywodór i różnica singlet–tryplet są tu kwantem estymatora, a nie wynikiem fizycznym [797]. Okno kończące się w apocentrum usuwa ten efekt na orbitach umiarkowanie mimośrodowych, ale nie na najbardziej wydłużonych: tam okno stałego czasu obejmuje różną liczbę obiegów, bo okres zależy od energii orbity, więc niezmienniczą miarą jest kąt precesji na obieg radialny; poza tymi orbitami singlet i tryplet wodoru różnią się o najwyżej $2\cdot10^{-4}$ [798]. Mierząc kąt precesji na obieg radialny (przejścia peryapsy liczone w samym biegu), reguła różnicowa wodoru z siłami od momentów magnetycznych przechodzi w 0,2 % dla obu stanów spinowych, luka wodór–antywodór spada poniżej 0,4 %, a średnie rozszczepienie 2P wynosi 10 969,74 MHz wobec zmierzonych 10 969,045(15) MHz; rozbieżności wcześniejszych pomiarów wynikały z liczby obiegów w oknie o stałym czasie [799]. Na dziewięciu ziarnach trypletu i trzech singletu reguła przechodzi w każdym układzie w 0,2 %, a średnie w 10⁻⁴, więc klasyczna część poprawki 9/8 Borna do \(\langle r^{-3}\rangle\) wynika z ruchu orbity, a importem pozostaje tylko sam przepis różnicowy; rozrzut ziaren znosi się w parze wodór–antywodór, zostawiając stałą nadwyżkę +6,5·10⁻⁵ wobec pomiaru o nieustalonym źródle [800]. Ścieżka sekularna, uśredniająca precesję po węzłach elipsy Keplera z prędkościami nierelatywistycznymi, zgadza się z tym pomiarem w 10⁻⁴ dla obu stanów spinowych, a zastąpienie węzłów relatywistycznymi zmienia ją o mniej niż 2·10⁻⁷, bo kąt precesji na obieg nie zależy w tym rzędzie od przeliczenia pędu na prędkość; czynnik Borna tej ścieżki odtwarza regułę różnicową mechaniki do 1,1·10⁻⁴, a rozszczepienie 2P wynosi 10 968,57 MHz [801]. Pozostała różnica średniej sekularnej i mechaniki na orbitach wydłużonych (ok. −0,43 \(v_p^2/c^2\)) jest kształtem relatywistycznej orbity: węzły na rozecie Sommerfelda zmieniają kąt na obieg dokładnie o przewidziane przed rachunkiem \(3\alpha^2/(2L^2)-\alpha^2/(2n^2)\), reszta spada do ≤ 2·10⁻⁵ dla obu stanów spinowych, a 2P z tej średniej wynosi 10 968,88 MHz, 0,99999 pomiaru [802]. Nadwyżka reguły różnicowej mechaniki (2P = 1,000065 pomiaru) jest w 65–82 % tym samym członem α² orbity relatywistycznej i tempa BMT, który reguła różnicowa przenosi inaczej niż reguła Borna; wyprowadzony przed biegami wzór był dwukrotnie za duży (pominięte poprawki v²/c² samego tempa precesji), a po zdjęciu członu 2P wynosi 10 969,18 MHz, 1,000012 pomiaru, z resztą (1–3)·10⁻⁵ niewyjaśnioną [803]. Miara na obieg jest od tego miejsca odporna na fałszywe apsydy (histereza detektora i filtr odcinków); na 524 seriach wcześniejszych pomiarów zmienia tylko jeden bieg [804]. Pozostała reszta (1–3)·10⁻⁵ okazała się błędem kroku całkowania, a nie brakującym członem fizycznym: przy dwukrotnie drobniejszym kroku spada do 15–29 %, a w ekstrapolacji do zera mechanika pokrywa się ze średnią Sommerfelda w 7·10⁻⁶, co daje 2P 10 969,43–10 969,49 MHz z regułą różnicową i 10 968,85–10 968,91 MHz bez jej członu α², dla obu stanów spinowych [805]. Trzeci, jeszcze drobniejszy krok potwierdza monotoniczną zbieżność: w granicy reszta wynosi kilka 10⁻⁶, a 2P z regułą różnicową 10 969,48 MHz (1,00004 pomiaru), bez jej członu α² 10 968,91 MHz (0,99999), tak że wybór reguły w rzędzie α² nie zależy już od kroku [806]. Pomiar rozstrzyga to bez członu QED tej samej wielkości, bo prawie całe QED przedziału 2P to anomalia momentu elektronu, którą zawiera precesja; wynik jest jednak negatywny dla obu przepisów: różnicowy daje 10 969,48 MHz, Borna 10 968,88 MHz, a zmierzone 10 969,045 MHz leży między nimi — żaden przepis na tempie precesji nie odtwarza poprawki Diraca 5/8 α² [807]. Odtwarza ją natomiast precesja apsyd samej orbity: wzdłuż J_r + L = 2ħ jej całka po L jest różnicą energii torusów, i przy przypisaniu Sommerfelda k = j + ½ z anomalią ze spinu daje 10 969,068 MHz, w 0,85σ od pomiaru — człon 5/8 α² w 103 ± 1,4 %; kontrola kwadratury wymaga jeszcze powtórzenia w granicy kroku [808]. Powtórzona w granicy kroku daje zgodność trzech i czterech węzłów w 0,0005 MHz, co potwierdza wynik; różnica anomalii wodoru i antywodoru okazuje się orientacją spinu jądra względem orbity, a nie łamaniem symetrii C — wodór z odwróconym spinem jądra odtwarza antywodór do 7·10⁻¹⁶ [809]. Skoro orbita niesie pełny człon Diraca, energia poziomu, z której silnik bierze energię fotonu, przechodzi z rozwinięcia Breita do α⁴ na dokładną energię torusa Sommerfelda (z masą zredukowaną, dla par niebędących cząstka–antycząstka): 2P wodoru 10 969,070 MHz, 0,99σ od pomiaru, w 0,001 MHz zgodne z precesją apsyd orbity, pozytonium bez zmian bajt w bajt; reszta 1S–2S maleje z −3,94 do −3,16 MHz. Status domyślny czekał na powtórzenie jednej kontroli, której próg był równy rozdzielczości wydruku [810]; przy pełnej precyzji zmiana jest identyczna dla obu ustawień spinu protonu co do bitu [811]. Ta sama droga prowadzi poza regułę Borna w pozytonium: człon relatywistyczny energii orbity dwóch ciał zależy od momentu pędu niezależnie od stosunku mas, więc różnica centralna Borna dla ⟨r⁻³⟩ jest dokładnie różnicą energii dwóch torusów orbity, także dla Ps; dla 2P pozytonium przewiduje to 5 474,642 MHz do zmierzenia z precesji apsyd [811]. Pomiar na zcałkowanej orbicie pozytonium daje 5 475,920 MHz (o-Ps; p-Ps 5 475,772 MHz): rząd α⁴ jest trafiony, a klasyczne 8/9 wykluczone, lecz nadwyżka 2,3·10⁻⁴ — człon α⁶ ruchu dwóch równych mas, kilkakrotnie większy od jednociałowego i jeszcze niezbieżny w kwadraturze — przekracza próg rejestracji, więc ⟨r⁻³⟩ trypletu pozostaje formalnie regułą Borna [812]. Przyczyną nadwyżki okazała się ścieżka pomiaru: z wyłączoną reakcją całkuje ona siły opóźnione, których człon rzędu 1/c³ jest połową tłumienia promienistego dipolu pary — przewidziana utrata energii zgadza się z dryfem okresu orbity o-Ps do 6–8 %. Tempo obrotu peryapsium wzięte z torusa startu daje 5 473,136 MHz, czyli 1 − 5,2 α² przewidywania, przy zbieżnej kwadraturze; kontrole szumu miary nie przeszły jednak progów, więc przeklasyfikowanie czeka na pomiar z siłą zachowawczą, której silnik używa w produkcji [813]. Z tą siłą (Coulomb + Darwin) orbita nie traci energii, a różnica torusów wynosi 5 473,270 MHz, 1 − 4,7 α² przewidywania, jednakowo dla o-Ps i p-Ps; niezależna całka tych samych równań daje jednak 5 474,791 MHz, a różnica ma postać stałej poprawki do tempa apsyd, której źródła w pętli silnika jeszcze nie ustalono, więc reguła Borna pozostaje importem [814]. Źródłem okazała się numeryczna osłona odległości pozytonium, \(r_c=\sqrt{r^2+\varepsilon^2}\) z ε = 9,67 fm: po jej powiększeniu i zmniejszeniu silnik zgadza się z niezależną całką z osłoną do 10⁻⁶, efekt rośnie jak ε², a w granicy ε → 0 różnica torusów wynosi 5 474,791 MHz, 1 + 0,51 α² przewidywania rzędu α⁴, jednakowo dla o-Ps i p-Ps. Czynnik ⟨r⁻³⟩ trypletu pozytonium jest więc w modelu wielkością zmierzoną na orbicie, a nie regułą przyjętą z mechaniki kwantowej; importem pozostają części kątowe [815]. Poprawka następnego rzędu (α⁶) do tej różnicy nie jest natomiast w modelu jednoznaczna: dokładne zmienne działanie–kąt lagranżjanu Darwina dają na torusach n = 2 nadwyżkę 0,123 MHz, a silnik, który w sile Darwina zastępuje przyspieszenia przyspieszeniami kulombowskimi, 0,149 MHz; start silnika leży na torusie do 5·10⁻⁸ ħ, więc różnica pochodzi z wariantu równań, nie z warunków początkowych. Oba warianty są poprawne do rzędu \(1/c^2\), a pełny rząd α⁶ wymagałby członów pola rzędu \(1/c^4\); różnica leży ponad dwa rzędy pod rozdzielczością pomiarów [816, 817]. Pięciokrotnie mniejsza osłona (0,01 r*) usuwa ten artefakt z orbity zgodnie z przewidywaniem (−0,059 zamiast −1,501 MHz) bez zmiany wodoru, walidacji i kosztu, ale wstępnie zarejestrowana ocena odrzuciła ją przez błąd odczytu dwóch wierszy statystyki, więc domyślną pozostaje 0,05 r* [818]. Powtórzenie z nowym, wstępnie zarejestrowanym planem, nowymi ziarnami i testem na wielkościach czułych na osłonę przyjęło 0,01 r* jako domyślną: przełącznik odtwarza stan sprzed bajt w bajt, wodór i walidacja bez zmian, orbita n = 2 zgodna z przewidywaniem do 0,0011 MHz, statystyka produkcji p-Ps i o-Ps bez zmian [819]. Rozkład reszt multipletu n = 2 Ps względem pięciu pomiarów tripletu wymaga zależności od J (samo wspólne przesunięcie odrzucone, p = 0,003), ale podział przez pełną teorię QED pokazuje, że własny brak modelu jest wspólny (−1,55 MHz, bloki rzędu α⁶), a zależność od J niesie znane napięcie teorii z pomiarem ν0 (4,5σ) [820]. Człon porządku operatorów w regule rzutu spinu na promień nie wynika z symetryzacji Weyla na torusie EBK w polaryzacji Schwingera — recepta chybia o czynnik rzędu jedności przy l = 1 (⟨S₁₂⟩ ³P₁ +0,31 zamiast +2), dokładnie zgodnie z przewidzianym wzorem — więc pozostaje regułą [821]. Rozpisanie średniej na przejścia l → l ± 1 z amplitudą klasyczną w środku przejścia i iloczynem Borna sąsiednich długości orbitalnych daje regułę rzutu dla jednego spinu ½ dokładnie (nadsubtelna wodoru, oba F), lecz nie dla trypletu pary (⟨S₁₂⟩ ³P₁ +1,625 zamiast +2) [822]. Rozkład trypletu na dwa spiny ½ sprowadza całą zależność od J do członu krzyżowego, który łączy tryplet wyłącznie z singletem o l′ = J; dla J = l przejścia nie ma, więc ⟨S₁₂⟩ = +2 dokładnie — wartość nieosiągalna dla pojedynczej konfiguracji klasycznej jest skutkiem reguły wyboru, a nie geometrii; amplitudy dla J = l ± 1 (l_>/(8(l′ + ½))) nie wynikają z amplitudy klasycznej w środku przejścia [823]. Składowe Fouriera członu krzyżowego na torusie singletu (długości reguły Q) dają te amplitudy tylko z dokładnością do dwóch członów rzędu ħ² (długość spinu w |u| i kwadrat kosinusa), więc pozostają regułą [824]. Na ścieżce mechanicznej kaskada wodoru (F = 0 i F = 1) ląduje po fotonie 4 → 3 do 3,3·10⁻⁴ poniżej szczebla; ponieważ cel kolejnego fotonu liczony jest od bieżącego n, a nie od szczebla całkowitego, niedobór dziedziczy się do 2p, gdzie foton 2p → 1s jest odrzucany (opóźnienie do ponad 80 τ(2p)); w pozytonium (p-Ps i o-Ps) lądowanie mieści się w tolerancji, a produkcja, liczona ścieżką sekularną, tego nie dotyczy [825]. Cel fotonu liczony od całkowitego szczebla \(n'=\mathrm{round}(n)-\Delta n\), przy wypłacie działania \(n-n'\) w oknie, usuwa dziedziczenie: w tym samym zestawie żaden foton nie jest odrzucany, wszystkie kaskady (wodór F = 0 i F = 1, p-Ps, o-Ps) dochodzą do 1s, a produkcja pozostaje bajt w bajt [826]. Pozostały dryf pojedynczego okna nie jest błędem całkowania (tolerancja 100× ostrzejsza go nie zmienia), lecz maleje z tempem wypłaty — przy oknie 5× wolniejszym 4× w wodorze (F = 0 i F = 1) i 25× w pozytonium — co wskazuje na nieadiabatyczność wypłaty [827]. Opóźnienie ponad Darwina, łącznie z drogą pola przez partnera, przesuwa tempo apsyd n = 2 w ramieniu ładunkowym o −0,156 MHz w pozytonium (p-Ps = o-Ps) i o +0,0001 MHz w wodorze (F = 0 i F = 1), poniżej niepewności pomiarów (0,61 MHz [Gurung 2020], 0,015 MHz [Hagley i Pipkin 1994]); z siłami ładunek-moment wstępny szacunek jest rzędu MHz w o-Ps i wodorze i pozostaje otwarty [828]. Wypłata okna w rytmie klasycznego promieniowania (działanie ∝ r⁻⁴, moment pędu ∝ r⁻³) zmniejsza ten dryf w wodorze ×0,32 (F = 0) i ×0,25 (F = 1), a po następnym fotonie ~12×, lecz w pozytonium (p-Ps i o-Ps) zwiększa go ~2× do 9·10⁻⁶; rytm wypłaty jest więc tylko częścią przyczyny [829]. Z siłami ładunek–moment opóźnienie przesuwa tempo apsyd n = 2 o +2,51 MHz w o-Ps, −0,84 MHz w wodorze F = 1 i +8,79 MHz w F = 0, ponad rozdzielczość pomiarów, przy p-Ps −0,13 MHz jak w ramieniu ładunkowym; wynik jest odporny na krok i okno ekstrapolacji [830]. Waga wypłaty w rytmie promieniowania połączona z oknem 5× wolniejszym nie mnoży zysków: dryf w wodorze spada do ×0,18 (F = 0) i ×0,21 (F = 1), a w pozytonium (p-Ps i o-Ps) do ×0,94 wobec ×0,04 samego wolnego okna — waga wnosi błąd systematyczny, prawdopodobnie z normalizacji średnimi Keplera [831]. Rozbicie części spinowej na człony, każdy osobno zastąpiony postacią natychmiastową, daje rozkład addytywny (suma = $\Delta_s$ do 4 %), w którym dominuje reakcja Thomasa, a nie przewidywana siła spin–orbita: o-Ps $+2{,}95$ MHz, wodór $F=0$ $+9{,}65$ MHz, $F=1$ $-1{,}70$ MHz, wobec spin–orbity $-0{,}11$ i $\mp 0{,}86$ MHz; wielkość rzędu setek dokładności linii 2P wskazuje raczej na rozbieżność dwóch zapisów członu Thomasa niż na fizykę opóźnienia [832]. Porównanie statyczne na dokładnej orbicie Keplera tę interpretację wyklucza: pęd Tulczyjewa z polem opóźnionym, lagranżjan $L_T$ i analityczny $H_T = k q_o q_p (\mathbf S\cdot\mathbf L)/(2 m^2 c^2 r^3)$ dają to samo tempo apsyd pierwszego rzędu (o-Ps $-1580{,}07$ MHz, wodór $\mp 6310{,}2$ MHz) z różnicą $\le 0{,}11$ MHz, więc przesunięcie $\delta_T$ jest efektem dynamicznym, nie formalnym [833]. Wstawienie pędu Tulczyjewa (siła tylko na nośnika spinu) zamiast $L_T$ do sumy natychmiastowej, bez opóźnienia, odtwarza je w ruchu: o-Ps $+3{,}11$ MHz, wodór $F=0$ $+9{,}97$ MHz, $F=1$ $-2{,}01$ MHz ($\times 1{,}03$–$1{,}19$ wartości z opóźnieniem), więc $\delta_T$ niesie postać członu Thomasa przy tym samym stanie startu, a nie opóźnienie [834]. Przesunięcie stanu początkowego o różnicę środków $\Delta x=(\mathbf S\times\mathbf v)/(2mc^2)$, $\Delta v=(\mathbf S\times\mathbf a)/(2mc^2)$, wyprowadzoną z równoważności obu równań ruchu w pierwszym rzędzie, usuwa $87$–$99\,\%$ tej różnicy (o-Ps $+0{,}041$ MHz, wodór $F=0$ $+0{,}34$ MHz, $F=1$ $-0{,}22$ MHz), a przesunięcie przeciwne ją podwaja; obie postacie członu Thomasa są zatem dynamicznie równoważne, a różnią się jedynie warunkiem początkowym [835]. Tryb opóźniony startowany z tego samego przeliczonego stanu traci dokładnie tę samą część (do $0{,}2\,\%$), a pozostaje różnica opóźnione − natychmiastowe o-Ps $-0{,}55$ MHz, wodór $F=0$ $-0{,}83$ MHz, $F=1$ $+0{,}96$ MHz (p-Ps bez zmiany, $-0{,}13$ MHz); część parzysta w wodorze wynosi $+0{,}06$ MHz, a po odjęciu reszty z [835] znika ($+0{,}0003$ MHz), więc opóźnienie działa w wodorze praktycznie tylko przez zależność od $F$ [836]. Rozbicie tej reszty pokazuje, że nie jest ona numeryczna (krok dwukrotnie mniejszy zmienia ją o $2$–$5\,\%$), w wodorze niesie ją wyłącznie przesunięcie elektronu (przesunięcie protonu daje $0{,}0000$ MHz), położenie i prędkość wnoszą po równo, a jeden czynnik amplitudy $\lambda^*=1{,}014$ / $1{,}035$ / $1{,}119$ (o-Ps, $F=0$, $F=1$) zeruje ją do $0{,}003$ MHz; wzór pierwszego rzędu ma więc poprawną postać i zbyt małą amplitudę, zależną od kształtu orbity, a część parzysta opóźnienia w wodorze wynosi $+0{,}0003$ MHz [837]. Ten odczyt czynnika amplitudy okazał się jednak artefaktem: dla cząstki próbnej mapowanie startu jest dokładne w rzędzie $S/c^2$, a start pomiaru w apocentrum, który zmniejsza niedopasowanie startu $9$–$46$ razy, zostawia resztę bez zmian (o-Ps $+0{,}0418$, wodór $F=0$ $+0{,}3406$, $F=1$ $-0{,}2146$ MHz wobec $+0{,}0411$, $+0{,}3404$, $-0{,}2155$ MHz w perycentrum, także w każdym węźle do ok. $5\,\%$); jest to więc niezależna od startu różnica dynamiki dwóch postaci sprzężenia Thomasa rzędu $1/c^4$, której część parzysta w wodorze ($+0{,}063$ MHz) przekracza czterokrotnie niepewność linii $2P$ [838]. Różnicę tę wyprowadzono analitycznie jako dokładną resztę sprzężenia obu postaci przez przesunięcie $\xi=(S\times v)/(2mc^2)$, uśrednioną na orbitach Keplera bez wolnych parametrów: daje ona o-Ps $+0{,}0450$, wodór $F=0$ $+0{,}3583$, $F=1$ $-0{,}2306$ MHz, czyli $5$–$8\,\%$ więcej niż pomiar, a jej część parzysta w wodorze ($+0{,}064$ MHz) pochodzi z członów $S^2$ (Thomas razy Coulomb i razy magnetyczne sprzężenie spin–orbita), nieparzysta zaś z boostu dipola w członie Thomasa i z kinematyki $\gamma$ — jest to więc efekt rzędu $m\alpha^6$ [839]. Porównanie dynamiki z klasyczną granicą hamiltonianu Foldy’ego–Wouthuysena równania Diraca (wodór jako cząstka próbna) pokazuje, że żadna z postaci — L_T czy Tulczyjewa, ze spinem z dipola laboratoryjnego czy własnego — nie odtwarza rzędu $\alpha^6$ z dokładnością $0{,}015$ MHz: najbliższa, L_T z dipolem własnym, odbiega o $+0{,}198$ / $-0{,}349$ MHz ($F=0$ / $F=1$); część nieparzysta błędu pochodzi z boostu dipola i z braku czynnika $1/(\gamma+1)$ precesji BMT w sile spin–orbita, a parzysta ($S^2$) wynosi $-0{,}076$ (L_T) lub $-0{,}012$ MHz (Tulczyjew) [840]. Spin z dipola własnego i dokładny czynnik BMT $a+1/(\gamma+1)$ w sprzężeniu spin–orbita (dodatek do lagranżjanu $-(1/(\gamma+1)-\tfrac12)\,v\cdot W$, bez $g$, więc anomalia $g_e$ zostaje nietknięta) usuwają część nieparzystą do $4\cdot10^{-5}$ MHz; zostaje część parzysta $-0{,}0757$ MHz, wspólna dla $F=0$ i $F=1$, a pełna dynamika zgadza się z rachunkiem statycznym do $0{,}06\,\%$ (o-Ps $-0{,}0745$, wodór $\mp0{,}526$ MHz) [841]. Pozostała część parzysta to dokładnie człon $A^2/(2m)$ prędkościowego sprzężenia spin–orbita ($-0{,}0757$ MHz); po kwantowym uporządkowaniu spinu ½, $(E\times S)^2\to\hbar^2E^2/2$, daje on $-0{,}197$ MHz, podczas gdy niekontaktowy człon $\hbar^2$ hamiltonianu Foldy’ego–Wouthuysena dla stanów $P$, $-\hbar^2(\nabla V)^2/(32m^3c^4)$, daje $+0{,}098$ MHz — sprzężenie powinno więc działać przez pęd kanoniczny, bez członu $A^2/(2m)$ [842]. Odjęcie tego członu ($\delta L=+\mathcal A^2/(2\mu)$, sprzężenie w pędzie kanonicznym) wraz z poprawką [841] daje dla wodoru klasyczną granicę Diraca w rzędzie $\alpha^6$ w całości ($-0{,}00005$ / $-0{,}00012$ MHz w $F=0$ / $F=1$), a w o-Ps obie poprawki niemal się znoszą ($+0{,}011$ MHz łącznie) [843]. Część spinowa silnika w rzędzie $c^{-2}$ zgadza się z dwuciałowym hamiltonianem spin–orbita z odrzutem i oddziaływaniem dipol–dipol w o-Ps, p-Ps i wodorze (ekstrapolacja skalowaniem orbity, wyraz wolny $\le 1{,}7\cdot10^{-8}$); reszta rzędu $\alpha^6$ w o-Ps, $-0{,}100$ MHz, nie ma klasycznego odniesienia dwuciałowego [844]. Wyniki 840–844 składają się w zamknięty łańcuch (do $0{,}0002$ MHz statycznie i w pomiarze dynamicznym); obie poprawki pozostają przełącznikami pomiarowymi, domyślnie wyłączonymi, bo opóźniona ścieżka pomiaru nie ma ich odpowiednika — postać zgodna z Diracem służy porównaniom z teorią, postać domyślna porównaniom z opóźnieniem [845]. Przeniesienie postaci zgodnej z Diracem do opóźnionej ścieżki pomiaru (różnica sił obu postaci dodana w tym samym stanie) nie zmienia udziału opóźnienia: wodór $\mp1{,}174$ MHz wobec $\mp1{,}175$, para pozytonium $-0{,}135$ MHz bez zmiany, orto-pozytonium $-0{,}547$ wobec $-0{,}593$ MHz (różnica poniżej niepewności pomiaru) — warunek równej postaci w obu ścieżkach jest spełniony [846]. Próba uczynienia tej postaci domyślną nie przeszła reguły kontroli bajt w bajt (5 z 7; w dwóch biegach jeden dodatkowy wiersz wydruku przy identycznych wynikach), więc obie poprawki pozostają przełącznikami pomiarowymi [847]. Po ograniczeniu poprawki opóźnionej do ścieżki z opóźnieniem (wywoływało ją przygotowanie przyczynowej przeszłości trajektorii) wszystkie kontrole przeszły, a postać zgodna z Diracem stała się domyślną postacią pomiaru w obu ścieżkach; produkcja nie zmienia się [848]. Pozostała różnica w orto-pozytonium nie wynika z warunku startu — przy starcie przeliczonym na środek Tulczyjewa wynosi tyle samo (−0,545 MHz) — lecz z doklejenia natychmiastowej poprawki do sumy opóźnionej, która działa tam o 1,5 % słabiej; czystszą wartością udziału opóźnienia jest więc −0,593 MHz z postaci opóźnionej [862]. W konsekwencji domyślną postacią pomiaru stała się postać opóźniona, ta sama, którą liczy produkcja: suma opóźniona bez natychmiastowej łaty, suma natychmiastowa z członem Thomasa w postaci Tulczyjewa, obie ze startem w środku Tulczyjewa; czternaście kontroli odtworzyło archiwa bajt w bajt, produkcja nie zmieniła się, a postać zgodna z Diracem pozostała jawnie włączanym odniesieniem — w wodorze przesuwa ona obie sumy wspólnie o około 0,8 MHz, nie zmieniając udziału opóźnienia [863]. Start w środku Tulczyjewa liczony dokładnie w v/c, a nie w pierwszym rzędzie, zmienia każdą sumę o najwyżej 0,0003 MHz, a udział opóźnienia w orto-pozytonium o −0,00025 MHz — ponad próg przewidziany w rejestracji, lecz 2400 razy poniżej niepewności pomiaru linii; w pozytonium suma opóźniona reaguje na start o rząd wielkości silniej niż natychmiastowa, co może być granicą jej szumu [864]. Sztuczne zaburzenie startu tej samej wielkości potwierdziło to: suma natychmiastowa odpowiada liniowo, a opóźniona w pozytonium ma nieliniowy próg szumu około 0,0002 MHz, rosnący z mimośrodem orbity, w którym mieści się skutek startu drugiego rzędu — start pierwszego rzędu wystarcza [865]. Pośrednio, przez teorię Diraca — która z poprawkami QED zgadza się z pomiarem przedziału 2P₃/₂ − 2P₁/₂ wodoru, a jej człon rzędu α⁶ pomiar rozdziela 24-krotnie — z linią 2P zgadza się tylko postać L_T z dipolem własnym, czynnikiem BMT i pędem kanonicznym; postać Tulczyjewa jest dalej od Diraca na każdym etapie poprawek, a w najlepszej wersji zostaje jej reszta zależna od kierunku spinu, sześciokrotnie większa od niepewności pomiaru, co wskazuje raczej na niespójność jej zapisu w silniku niż na fizyczny wybór środka [866]. Te same dwie poprawki — dipol własny i czynnik BMT — dołożone do opóźnionej części pomiaru przesuwają tempo precesji dokładnie tak jak w części natychmiastowej, w wodorze do dwóch dziesięciotysięcznych, a udział opóźnienia zostaje nietknięty; opóźniona postać zbliża się przez to do Diraca z około pięćdziesięciu pięciu do pięciu–siedmiu niepewności pomiaru [867]. Pierwszy krok prototypu dynamicznego w trzech wymiarach — dokładne trójwymiarowe funkcje radialne z poprawką Langera — daje poziomy Bohra i chroni orbity przed spadkiem na centrum, ale wyboru orbity zgodnej z regułą kwantowania nie przenosi: zamiast jednoznacznych torusów układ osiada w trwałych mieszankach sąsiednich modów, a stanów o zerowym momencie pędu prawie nie odwiedza; ten etap nie przeszedł bramki [868]. Rozbicie przyczyny pokazało, że nie jest ona pojedyncza — schodkowa faza ruchu kątowego przeszkadza tylko częściowo — i że wybór orbity wymaga fazy Maslova źródła, a nie wynika z samego widma pola; zarazem stan o zerowym momencie pędu, odpowiednik stanu podstawowego, nie jest atraktorem: układ opuszcza go i bardzo dokładnie osiada na wyższej orbicie kołowej [869]. Rachunek domknięcia fazy pokazuje, że poziomy Bohra wyłaniają się z pętli źródło–pole tylko wtedy, gdy pole zna potencjał, albo gdy jest lokalną pamięcią bez rozchodzenia się, a źródło liczy fazę jako całkę pędu po drodze; pole swobodne z naturalnym zegarem daje inne widmo, odległe od zmierzonej linii 1S–2S o co najmniej 28 %, a ta sama reguła z pędem relatywistycznym odtwarza przedział struktury subtelnej Diraca tylko przy całkowitych liczbach kwantowych [870]. Prototyp takiego pola lokalnego, z retardacją i fazą precesji momentów magnetycznych, nie zablokował żadnej orbity na całkowitym N w czasie symulacji, choć we wszystkich biegach nierelatywistycznych orbita przesuwała się ku poziomowi przewidzianemu przez ten rachunek, a przy zegarze lagranżjanu blokowała się na wartościach niecałkowitych 4/3 i 8/3; ograniczeniem okazał się czas wychwytu, a nie położenie poziomów [871]. Uruchomiony ze startów bliskich poziomom ten sam prototyp wychwytuje orbity na poziomach Bohra n = 1, 2, 3 w wodorze i pozytonium, także z siłami opóźnionymi, a linia 1S–2S z tych orbit odbiega od pomiaru o −1,8·10⁻⁵ (wodór) i +3,8·10⁻⁵ (pozytonium), przy czym odchyłka od Bohra znika wraz z czasem pamięci pola; orbita prawie radialna stanu n = 1 spada jednak na centrum [872]. Spadek ten okazuje się skutkiem skończonej szerokości jądra, którym źródło zapisuje fazę w polu: przy jądrze pięciokrotnie węższym orbita n = 1 o mimośrodzie 0,95 zachowuje moment pędu i blokuje się na poziomie w wodorze i w pozytonium, a zagęszczenie siatki niczego nie zmienia; prosta reguła geometryczna (stosunek półosi do szerokości jądra) nie opisuje jednak progu, bo orbita n = 2 o tych samych proporcjach tylko powoli traci moment pędu [873]. Prerejestrowany test tej reguły ją obalił: przy mimośrodzie 0,85 orbita z szerokim jądrem trzyma się, a przy n = 2 i 3 żadna orbita nie spada; spadek ogranicza się do orbit prawie radialnych n = 1 o momencie pędu poniżej ħ, a każda orbita, która przetrwała, zablokowała się na poziomie Bohra [874]. Po dodaniu pełnego tłumienia promienistego (reakcja Landaua–Lifszyca razem z siłami opóźnionymi, zgodne z mocą Larmora dipola) blokady na n = 1 i 2 przetrwały przy fizycznej prędkości światła w wodorze i pozytonium, we wszystkich czterech kanałach spinowych, a pękają przy c = 10; zablokowany stan promieniuje jednak pełną mocą Larmora, a pole dopłaca wypromieniowaną energię, co oznaczałoby świecenie stanu podstawowego, którego doświadczenie nie zna [875]. Jeśli promieniuje nie cząstka, lecz gęstość |ψ|² zapisanego pola, stan zablokowany jest prawie ciemny: zmierzony stosunek mocy wynosi (ΓT/π)² (wodór n = 1: 3,8·10⁻⁶), zgodnie z rachunkiem na papierze, osobno w czterech kanałach spinowych; ciemność wynika jednak z długiej pamięci pola, a nie z kwantyzacji, bo orbita niezablokowana przy n = 2 świeci tak samo, a przy n = 1 jaśniej tylko przez szew fazy na granicy obiegów [876]. Gdy dynamikę puszczono z reakcją promienistą liczoną od dipola tej gęstości, blokady n = 1 i 2 przetrwały przy fizycznym c (i nawet przy c = 10), pole przestało dopłacać energię, a wypromieniowana moc zgadza się z (ΓT/π)² we wszystkich czterech kanałach spinowych; zarazem przejście 2 → 1 nie zachodzi (bez pola prowadzącego trwa ok. 16 µs zamiast 1,6 ns i nie daje linii przy różnicy energii), więc model w tej postaci ma ciemny stan podstawowy, ale nie ma widma emisyjnego [877]. Po nadaniu polu częstości własnej równej energii zapisu człon krzyżowy dwóch pierścieni sąsiednich poziomów tworzy dipol obracający się z częstością (E₂ − E₁)/ħ — warunek częstości Bohra i regułę wyboru Δn = ±1 — o amplitudzie danej przekryciem pierścieni, zgodnej z rachunkiem w wodorze do 5 %; natężenie linii zależy jednak wykładniczo od szerokości pola (tempo przejścia mechaniki kwantowej wymaga pierścienia szerokiego jak funkcja falowa), a częstość przypisana każdemu zapisowi przesuwa blokady pod polem prowadzącym o ok. 10⁻⁵ [878]. Pole tej szerokości nie niszczy poziomów n = 1, 2: w 34 biegach (orbity kołowe i eliptyczne do e = 0,95, wodór F = 0 i F = 1, pozytonium p-Ps i o-Ps) żadna orbita nie spadła, a blokady fazy ustalają się 3–6 razy wolniej niż przy wąskim polu; prerejestrowana reguła główna nie przeszła, bo wychwyt wodoru n = 1 nie zakończył się w zadanym czasie, a blokowana jest faza całkowita z członem spinu, nie samo działanie orbitalne [879]. Prerejestrowane potwierdzenie z tą definicją i c = 137 przeszło: wszystkie orbity kołowe n = 1, 2 we wszystkich czterech kanałach zatrzaskują się na poziomie zarówno od góry, jak i od dołu, w ten sam stan do 5·10⁻⁷, a orbity o e = 0,95 nie spadają; linia 1S–2S wodoru z tych blokad odbiega od pomiaru o −4,2·10⁻⁵ [880]. Start emisji spontanicznej z czystego stanu n = 2 jest jednak zablokowany: bez pierścienia n = 1 nie ma dudnienia, a opór o stałej mocy równej mocy linii kwantowej (i dziesięciokrotnie większej) nie rusza blokady n = 2 w żadnym z czterech kanałów spinowych, bo siła prowadząca zwraca 98–99 % zabranej energii; blokada ustępuje dopiero przy ok. 100 (wodór) i 100–300 (pozytonium) krotności tej mocy, po czym zejście jest swobodne, a blokada n = 1 nie łapie [881]. Gdy siła prowadząca może oddać cząstce tylko energię wcześniej od niej pobraną (konto energii pola bez zewnętrznego źródła), a opór ma moc dudnienia $4fP_{QM}p_1p_2$ z ziarnem $p_1$, przejście $2 \to 1$ zachodzi dynamicznie i kończy się blokadą $n = 1$ we wszystkich czterech kanałach spinowych, z tempem równym logistyce do 0,2 % i energią przejścia wodoru 121,5724 nm, $-4{,}2 \cdot 10^{-5}$ od pomiaru; pole zatrzymuje przy tym 0,7–4,5 % energii przejścia [882]. Gdy wagi $p_1, p_2$ zastąpić wagami $a_n = |c_n|^2/Z_n$ z harmonicznych kątowych pola (kalibrowanymi czystym pierścieniem), przejście nie zachodzi: po skoku na $J \approx 1{,}865$ pole nie zawiera pierścienia $n = 1$ ($a_1 \sim 10^{-4}$), pierścień $n = 2$ się rozfazowuje, a cząstka zatrzymuje się w 8/8 biegach — pole pamięta tylko przebyte orbity; przy wolniejszym zejściu udział pola w energii przejścia rośnie jak $f^{-0,6}$ (5,8 % dla wodoru, 7,8 % dla Ps), co przy $f \to 1$ wymaga zwrotu energii z pola [883]. Wagi pola mają postać krzywych Lorentza w $J$, $|c_m| = a A_m(a) g / |i(J - m) + \Gamma T_J / 2\pi|$, co odtwarza zmierzone $a_1$ do 0,3 % przy trzech wartościach $\Gamma$, dwóch siatkach i trzech skokach; zwrot $2\Gamma E_f$ z konta pola do promieniowania daje foton równy $|\Delta E|$ do $3 \cdot 10^{-8}$ przy każdym $f$, lecz przesuwa blokadę $n = 1$ do $J_\phi = 0{,}99974$ (wodór), $0{,}99967$ (Ps), co oddala linię wodoru od pomiaru do $+6{,}6 \cdot 10^{-4}$; zwrot do cząstki nie kończy zejścia w czasie biegu przy $f = 1000$ [884]. Statyczna blokada $n = 1$ z pustym kontem nie przesuwa się ($|\Delta J| \sim 10^{-8}$), a obcinanie względem średniej konta z obiegu nie usuwa przesunięcia w przejściu, które powstaje w ostatnich $\sim 3000$ j.a. szybkiego zejścia; zwrot energii do cząstki przy dłuższym biegu kończy zejście z blokadą $J_\phi = 0{,}99998$ i linią wodoru $+3{,}5 \cdot 10^{-6}$ od pomiaru, lecz ze złym znakiem rozszczepienia $F = 1 - F = 0$ [885]. Przesunięcie rośnie z siłą prowadzenia podliniowo względem prędkości lądowania (ani czysty przestrzał, ani równowaga), natomiast ograniczony debet konta pola $E_f \geq -\epsilon$ podnosi blokadę dokładnie o $\epsilon / \mu$, a przy $\epsilon = 10^{-3}$ przywraca $J_\phi = 1$ do $3 \cdot 10^{-6}$ i linię z poziomów $-4{,}2 \cdot 10^{-5}$ (wodór), kosztem fotonu większego od $|\Delta E|$ o dług ($\sim 10^{-3}$) [886]. Relaksacja konta pola do zera w obie strony (zwrot $2\Gamma E_f$ ze znakiem do promieniowania) przywraca blokadę $J_\phi = 1$ we wszystkich kanałach przy dowolnie małym debecie, w czasie $t_r = \mu |d_B| / (2\Gamma\epsilon)$ (wodór do 0,2 %), i zamyka foton pozytonium do $5 \cdot 10^{-6}$; w wodorze zostaje niedobór $1{,}6 \cdot 10^{-5}$, związany z oporem, który na blokadzie leżącej $1{,}3 \cdot 10^{-5}$ Ha nad $-\mu/2$ nie gaśnie [887]. Po zliczeniu bilansu od włączenia oporu i odniesieniu prawa oporu do energii statycznej blokady $n = 1$ przejście $2 \to 1$ kończy się blokadą $J_\phi = 1$ do $2{,}6 \cdot 10^{-6}$, długiem pola $\leq 2{,}3 \cdot 10^{-7}$ Ha i fotonem równym $|\Delta E|$ do $7 \cdot 10^{-7}$ we wszystkich czterech kanałach; linia z poziomów i z fotonu jest jedną liczbą: wodór $-4{,}3 \cdot 10^{-5}$ od pomiaru, $F = 1 - F = 0$ równe $0{,}415$ zmierzonej wartości [888]. Energia każdej blokady jest energią Bohra przy działaniu $J_\phi + s$, gdzie $s = \sum_k M_{S,k} c_k \mu / (M_k c^2 n^2)$ jest kątem precesji Thomasa–BMT w obiegu, $c_k = (g_k/2 - 1/2) M_{\neg k}/M + (g_k/2) M_k/M$; wzór zgadza się z biegami do $4 \cdot 10^{-5}$ (24 blokady, $n = 1, 2$, $c = 137$ i $274$), a linia z przejścia rozkłada się na Bohra, ten składnik i przesunięcia $J_\phi$ z resztą $\leq 10^{-9}$ Ha; stosunek $0{,}415$ rozszczepienia $F = 1 - F = 0$ do pomiaru wynika z $(3/8)(31/32)/(7/8)$ — przesunięcia modelu skalują się jak $n^{-5}$, a nie $n^{-3}$ [889]. Na orbitach eliptycznych faza spinowa skaluje się jak $1/L^2$ (do $7 \cdot 10^{-5}$), więc przy równym $L$ rozszczepienie $F = 1 - F = 0$ maleje jak $n^{-3}$ ($-465{,}9$ MHz dla pary kołowa $n = 1$ → elipsa $n = 2$, $L = 1$), przy niezmienionym współczynniku $3/8$ względem Fermiego; w MODE 1 energia orbit kołowych jest energią Sommerfelda do $0{,}3$ %, natomiast elipsy niosą niewyjaśnione stałe przesunięcie energii ($+1{,}7 \cdot 10^{-6}$ i $+8{,}2 \cdot 10^{-7}$ Ha), a przewidywane kwantowanie relatywistyczne elipsy nie potwierdziło się [890]. Przesunięcie energii elips jest składnikiem prowadzenia pierwszego rzędu w $\kappa$: znika przy $\kappa = 0$ (do $3 \cdot 10^{-11}$ Ha), skaluje się jak $0{,}5000$ i $2{,}0004$ przy $\kappa \times 0{,}5$ i $\times 2$ i nie zależy od kroku całkowania; energię poziomów eliptycznych należy więc ekstrapolować do $\kappa \to 0$ [891]. Po takiej ekstrapolacji energia relatywistycznych elips wodoru leży $2{,}3\,\%$ ($n = 1$, $e = 0{,}6$) i $9{,}0\,\%$ ($n = 2$, $e = 0{,}866$) od energii Sommerfelda z działaniem $J_r + L$, a wariant z precesją peryhelium w działaniu odpada ($0{,}29$ i $0{,}42$); relatywistyczna część linii kołowa $1 \to$ elipsa $2$ wynosi $+28\,843$ MHz wobec $+30\,082$ MHz, a elipsy pozytonium w MODE 1 nie blokują ($0/18$) [892]. Tę resztę wyjaśnia diagnostyka przy $\kappa = 0$: energia odczytywana w programach lokalnych miała człon Darwina z odwrotnym znakiem, a działanie liczono z pędem mechanicznym zamiast kanonicznego; oba błędy znoszą się na okręgu, nie na elipsie. Po poprawce elipsy wodoru zgadzają się z energią Sommerfelda z poprawką dwóch ciał $-1/(8 M c^2 a^2)$ do $0{,}1\,\%$, a pozytonium — do $0{,}15\,\%$ po uwzględnieniu rozpraszania przez wzajemne pola Liénarda–Wiecherta, $\dot E = -4\langle r^{-4}\rangle/(3 M \mu c^3)$ (połowa tłumienia dipolowego w Ps), które tłumaczy też brak blokad elips Ps [893]. Z obiema poprawkami wbudowanymi w program (energia Jacksona, zegar na działaniu kanonicznym) blokowane elipsy wodoru — bez spinu, $F=0$ i $F=1$ — dają po ekstrapolacji $\kappa \to 0$ energię Sommerfelda z poprawką dwóch ciał do $0{,}5\,\%$ ($n=1$), $0{,}2\,\%$ ($n=2$) i $0{,}07\,\%$ (orbita kołowa) bez poprawek po fakcie, a zegar kanoniczny przesuwa blokady wodoru najwyżej o $5\cdot10^{-9}$; elipsy p-Ps i o-Ps nadal nie blokują, z odstępem $J_\varphi - n \propto 1/\kappa$ [894]. Zwrot tej mocy — siła przeciwna do wzajemnego członu $1/c^3$, czyli pole wzajemne czasowo symetryczne do tego rzędu — sprawia, że elipsy Ps $n=1$ blokują we wszystkich kanałach, a $n=2$ przy dwóch z trzech wartości $\kappa$ ($15/18$); odstęp blokady rozkłada się wtedy na część stałą i koszt fazowy $S\,\dot E/\kappa$ o sztywności $S$ stałej w $\kappa$, zależnej od orbity i około $7{,}5$ raza mniejszej w Ps niż w wodorze [895]. Ta sama reguła obowiązuje dla pełnej samoreakcji Abrahama–Lorentza w wodorze, około $10^3$ razy silniejszej: przesunięcie blokady orbity kołowej zgadza się z $S\,\Delta\dot E/\kappa$ do $0{,}3\,\%$, a na elipsach — po uwzględnieniu okrąglenia orbity pod promieniowaniem — do $5\,\%$; orbita kołowa blokuje przy każdym $\kappa$, elipsy dopiero przy silniejszym prowadzeniu lub wcale. Koszt fazowy przesuwa jednak poziom 1S o $-1{,}8$ meV przy $\kappa$ domyślnym (${}\propto 1/\kappa$), podczas gdy składnik prowadzenia w energii elips rośnie ${}\propto\kappa$, więc prowadzenie nie może być źródłem energii promieniowania stanu związanego [896]. Jeśli natomiast moc samoreakcji wraca siłą wzdłuż prędkości (zwrot czasowo symetryczny, jak dla pól wzajemnych), koszt fazy znika we wszystkich kanałach ($|\Delta/P|\le 0{,}5\,\%$, orbity kołowe dokładnie), blokady i linia są takie jak bez samoreakcji, a pozostała siła bez mocy jedynie powoli wydłuża elipsy [899]; zwrot uśredniony po obiegu, oddający średnią moc i średni moment siły, usuwa także to wydłużanie (~$10^6$ razy), a blokady, kształt orbit i linia pokrywają się z przypadkiem bez promieniowania do ułamków µeV [900]. Pierwszy etap nowego planu — kwantowanie momentu pędu — dodaje źródłu drugą fazę, radialną, z fazą Maslova $-\pi/2$ w punktach zwrotnych, zapisywaną do drugiego pola lokalnego; blokada obu faz wymaga $J_r = n_r + \tfrac12$, czyli przy $J = n$ momentu pędu $L = l + \tfrac12$. Pole pamięta tę fazę i ciągnie $L$ ku najbliższej wartości $l + \tfrac12$ we wszystkich orbitach eliptycznych, z tempem $\propto \kappa$, lecz około $300$ razy za wolno, by stan ustalił się w czasie biegu; blokują tylko orbity kołowe, więc druga liczba kwantowa nie jest jeszcze dynamiczna [897]. Silniejsze sprzężenie drugiej fazy ($300$–$30\,000$ razy) nie pomaga: druga blokada ustala się szybko, lecz jej siła wykonuje pracę i przesuwa całe działanie $J$ zamiast samego $L$ — orbity spadają na centrum albo uciekają; okna siły, w którym współistnieją obie blokady, nie ma, a kwantowanie $L$ wymagałoby drugiej siły bez mocy [898]. Taka siła — składowa prostopadła do prędkości względnej — rzeczywiście oszczędza blokadę $J$ przy umiarkowanym sprzężeniu, lecz $L$ nie zostaje wychwycone: kołysze się wokół $l + \tfrac12$ bez tłumienia (w wodorze $\pm0{,}075$, w pozytonium $\pm0{,}105$ przy $n = 1$), a energia orbity przesuwa się jednorazowo przy wychwycie z przyczyny dotąd niewyjaśnionej; druga liczba kwantowa nadal nie jest dynamiczna, a pełny dipol ze zwrotami promieniowania staje się programem bazowym [901]. Bilans pracy wskazuje, że skok energii wykonuje pierwsza blokada, trzymająca działanie $J$ (zgodność do $3\cdot10^{-5}$ we wszystkich kanałach, około $-11$ meV w stanie podstawowym), a nie siła drugiej fazy; wyzwala go chwila wychwytu $L$, a jego wielkość rośnie z siłą drugiej fazy [902]. Nie jest to jednak skutek opóźnienia pola ani tempa wychwytu: powolne włączanie siły drugiej fazy opóźnia wychwyt, ale zostawia skok bez zmian (do $0{,}5\%$ we wszystkich kanałach), a krótsza pamięć pola skok powiększa; skok jest funkcją stanu końcowego — nową równowagą pierwszej blokady przy działającej drugiej sile [903]. W wersji quasi-trójwymiarowej, z płaszczyzną orbity obracającą się razem z momentem pędu, spinem jako wektorem precesującym według wzoru Bargmanna–Michela–Telegdiego i sprzężeniem spin–orbita wynikającym z tego samego wzoru, spin i płaszczyzna orbity precesują wokół całkowitego momentu pędu z tempem przewidzianym analitycznie do $2\cdot10^{-3}$ w wodorze i pozytonium, a przy spinie wzdłuż $L$ wynik płaski pozostaje dokładnie bez zmian [904]. Niewielka utrata długości całkowitego momentu pędu (do $2\cdot10^{-3}$) pochodzi wyłącznie od blokady fazy: bez niej moment pędu jest zachowany do $10^{-9}$, a ze słabnącą blokadą utrata maleje, choć ze spinem wolniej niż liniowo [905]. W relatywistycznej wersji programu stany $(n, L)$ z $L = l + \tfrac12$ utrzymywane przez blokadę ($(2, \tfrac32)$, $(3, \tfrac52)$) mają energię i tempo precesji apsyd Sommerfelda do 0,4 % i 0,3 %, ale bardzo wydłużone stany $L = \tfrac12$ blokady nie utrzymują i odbiegają o kilka do kilkudziesięciu procent, więc etap L3 nie jest zaliczony [906]. Zwężenie pola fazowego nie pomaga: blokada trzyma wtedy całkowity moment pędu lepiej, ale moment orbitalny stanów $L = \tfrac12$ odpływa jeszcze silniej (do 60 %), bo siła blokady przy peryapsis zmienia mimośród [907]. Dodatkowa blokada fazy radialnej z poprawką Maslova, działająca bez wykonywania pracy, utrzymuje wprawdzie fazę radialną i (przy słabym sprzężeniu) energię stanu $(1, \tfrac12)$ Sommerfelda do 0,12 %, ale sama nadaje orbicie wsteczną precesję większą od relatywistycznej, a przy silnym sprzężeniu rzuca orbitę na jądro [908]. Jej wkład do precesji okazuje się jednak liniowy w sile sprzężenia; ekstrapolowany do zera razem z blokadą fazy daje (po fakcie) precesję stanu $(1, \tfrac12)$ Sommerfelda do 0,5 % w wodorze i 0,1 % w pozytonium, przy energii wodoru głębszej o ok. 0,9 % [909]. Zarejestrowana z góry granica liniowa potwierdza to dla stanu $(1, \tfrac12)$ (precesja 1,003 × Sommerfeld, energia w 1 %), daje energię w 1 % także dla $(2, \tfrac32)$, ale stan $(2, \tfrac12)$ o mimośrodzie 0,968 przy słabszej blokadzie fazy nie trzyma $L$, więc linii 1S–2S z tej procedury jeszcze nie ma [910]. Przy mocniejszej blokadzie stan $(2, \tfrac12)$ trzyma $L$, a linia 1S–2S liczona z odchyłek energii przy $J = n$ zgadza się z celem modelu do $3\cdot10^{-7}$ — lecz cel, wzór Sommerfelda z $L = \tfrac12$, odbiega od pomiaru o $6{,}5\cdot10^{-5}$, bo poziomowi Diraca stanu S odpowiada $k = j + \tfrac12 = 1$ (z takim celem odchyłka spada do $2{,}9\cdot10^{-6}$, czyli przesunięcia Lamba) [911]. Złożony tak jak w silniku — orbita przy $L = \tfrac12$, energia stanu S przy $k = 1$ (Darwin jako import) i przesunięcie Lamba — poziom prototypu daje linię 1S–2S wodoru o $3{,}1\cdot10^{-7}$ od pomiaru, przy czym dynamika prototypu wnosi tylko resztę $-0{,}75$ GHz [912]. Ta reszta — odchyłka stanów o $L = \tfrac12$ ($-8{,}7$ µeV w 1S, $-11{,}1$ µeV w 2S) — występuje już w orbicie swobodnej, bez blokady fazy i bez siły $\chi$, więc pochodzi z dynamiki prototypu, nie z procedury granicznej; skok energii pod blokadą spełnia przy tym związek Keplera $\Delta E = \omega\,\Delta J$ (do 3 %), ale $\Delta J$ to przesunięcie startu orbity, nie działanie $\chi$ [913]. Rozkład tej odchyłki na składniki dynamiki pokazuje jednak, że jest ona liniowa w kroku całkowania i znika w granicy kroku zerowego (1S $+0{,}09$ µeV, 2S $+0{,}19$ µeV) tak samo jak bez samoreakcji — to błąd numeryczny pierwszego rzędu, związany z mocą samoreakcji zwracaną uśrednioną po obiegu, nie własność orbity o $L = \tfrac12$ [914]. Źródłem okazał się sam odczyt: energia była brana ze stanu po kroku zdarzenia, a odczytana w chwili peryapsis daje w wodorze odchyłkę $+0{,}1$ µeV niezależną od kroku i linię 1S–2S z orbit swobodnych $5\cdot10^{-9}$ od pomiaru; w pozytonium zostaje błąd kroku w samej dynamice [915]. Z tym odczytem granice blokady stanów 2S i $(2, \tfrac32)$ trafiają w część klasyczną silnika do $0{,}2$ µeV, a linia 1S–2S z granic schodzi do $-8\cdot10^{-8}$ od pomiaru; resztę niesie jeden składnik, około 1 µeV w stanie 1S pod blokadą, nieobecny w orbicie swobodnej [916]. Ten składnik okazał się położeniem orbity, a nie błędem energii: względem wartości Sommerfelda przy zmierzonych $J$ i $L$ energia zgadza się do $0{,}1$ µeV, a pod blokadą moment orbitalny osiada o około $2\cdot10^{-4}$ powyżej $\tfrac12$, coraz mniej przy mniejszym kroku; linia 1S–2S z granicy zerowego kroku leży $-3\cdot10^{-8}$ od pomiaru [917]. Część przesunięcia orbity swobodnej pochodziła ze startu (pęd relatywistyczny przy prędkości keplerowskiej daje moment $\tfrac12\gamma$); po poprawie startu orbita swobodna trafia w cel do $0{,}2$ µeV, ale pod blokadą $L$ i $J$ osiadają w tym samym punkcie z każdego startu — przesunięcie jest własnością warunku fazy blokady [918]. Ten warunek ma dwa zegary liczące różne cykle: faza źródła jest trzymana na pełny obrót kątowy $2\pi$, faza radialna na cykl od peryapsis do peryapsis; precesja Sommerfelda rozsuwa je o $p\approx10^{-4}$ na cykl, a momenty sił obu pól znoszą się co do procenta — położenie $(J, L)$ jest punktem równowagi tego przeciągania [919]. Zegar źródła poprawiony o precesję trzyma $J = n$ do $1{,}5\cdot10^{-5}$, ale przesuwa orbitę tylko wzdłuż $L$ przy stałym $J_r$; pozostała reszta stanu 1S to odchyłka zegara radialnego, $J_r$ poniżej $\tfrac12$, malejąca z siłą $\chi$ [920]. Rozkład sił na cykl pokazuje, że zegary nie odtwarzają sił elektromagnetycznych: moment $\chi$ znosi moment $\psi$ i jest $10^{4}$–$10^{6}$ razy większy od magnetycznego, a $\chi$ działa jako stały impuls radialny proporcjonalny do swojej siły; nadwyżka $J$ w kanałach ze spinem to działanie oddziaływania spin–orbita w obiegu, $\langle h_{so}\rangle T/2\pi$ do $4\cdot10^{-4}$ [921]. Zwrot średniego impulsu radialnego $\chi$ (siła prostopadła do prędkości, bez pracy) usuwa pchnięcie o pięć–sześć rzędów, ale nie przesunięcie zegara: granica $\kappa, q\to0$ daje $x_\chi\approx-1{,}3\cdot10^{-4}$ z zwrotem i bez, a linia 1S–2S wodoru przy kroku $H$ wynosi 2 466 061 344,008 MHz ($-2{,}8\cdot10^{-8}$ od pomiaru) — reszta orbity jest własnością fazy zegara $\chi$, nie jego siły [922]. Gdy zegar $\chi$ liczy fazę w układzie obracającym się z peryhelium (odjęta precesja razy szybkość $\psi$), suma odczytów obu zegarów zostaje przy $-5\cdot10^{-6}$, a akcja radialna przechodzi z $\tfrac12-1{,}25\cdot10^{-4}$ do $\tfrac12-2{,}1\cdot10^{-5}$: blokada trzyma całkowitą akcję $J_p+J_r=n+\tfrac12$, a resztę niesie odchyłka zegara $\psi$; linia 1S–2S wodoru bez spinu przy kroku $H$ wynosi 2 466 061 400,089 MHz ($-5{,}3\cdot10^{-9}$ od pomiaru), kanały nadsubtelne $-2{,}8\cdot10^{-8}$ [923]. Ta reszta, $J_p-n\approx0{,}15\,p$, jest proporcjonalna do precesji $p$ (przy $C=274$ stosunek $0{,}163$ wobec $0{,}150$ przy precesji zmniejszonej do $0{,}23$), nie zależy od siły zegara $\chi$ ani od gęstości siatki i tylko słabo od szerokości jądra pola ($0{,}136$–$0{,}173$ dla $W=1{,}6$–$3$); faza pola $\psi$ w miejscu cząstki jest opóźniona o kąt precesji zebrany w czasie pamięci pola, $\vartheta_\psi\approx-p/\gamma$, a reszta zegara jest stałym ułamkiem tego opóźnienia [924]. Zmiana pamięci pola $1/\gamma$ czterokrotnie potwierdza skalowanie opóźnienia fazy pola ($\vartheta_\psi\propto1/\gamma$), ale reszta zegara zostaje przy $0{,}150$–$0{,}160\,p$ — zbieżność z opóźnieniem była przypadkowa; od pamięci pola zależą natomiast akcja radialna i stała blokady ($J_r-\tfrac12$ od $-0{,}9$ do $-2{,}7\cdot10^{-5}$) [925]. Na orbicie swobodnej odczyt zegara odstaje od $J_r+L$ o $-0{,}13\,p$ w 1S i o $0$ w 2S, a w kanałach ze spinem o dodatkowe $-\tfrac12 p$ — faza spinu na cykl radialny zawiera kąt precesji, co tłumaczy nadwyżkę $L$ w kanałach nadsubtelnych; warunek zgodności fazy pola na zadanej orbicie precesującej daje przy wąskim jądrze $R=L-n$, przy jądrze rzędu orbity $-0{,}7$…$-0{,}9$ (1S) i $-1{,}07$ (2S, zmierzone $-1{,}13$), a w 1S silnik siedzi o ok. $p$ na cykl obok zgodności [926]. Różnica kanałów nadsubtelnych wobec kanału bez spinu ($-\tfrac12 p$) to cała faza spin-orbita elektronu ($\Phi_2/2\pi=1{,}00\,p$, sprzężenie Thomasa–BMT na orbicie $L=\tfrac12$), a nie brak w definicji; odchyłka orbitalna $-0{,}13\,p$ w 1S nie zmienia się po wyłączeniu zwrotu członu $1/c^3$, reakcji promieniowania ani członu kanonicznego [927], a maleje z krokiem całkowania mniej więcej jak $H^3$ (do $-0{,}002\,p$ przy $H/4$), więc jest błędem rachunku w peryhelium, nie fizyką; w pozytonium odpowiednik ($+0{,}31\,p$) od kroku nie zależy [928]. W blokadzie odczyt zegara $\psi$ w 1S wodoru prawie nie zależy od kroku ($+0{,}150\,p \to +0{,}141\,p$ przy $H/2$, granica $\approx +0{,}136\,p$), więc jest własnością blokady; energia 1S zmienia się o $-0{,}03\,\mu$eV, a linia 1S–2S bez spinu wynosi $-2{,}4\cdot10^{-9}$ od pomiaru [929]; w pozytonium odczyt i energia silnie zależą od kroku ($\sim H^2$) [929]. Przy tym samym kroku w 1S i 2S linia o-Ps zmienia się z krokiem tylko o $\sim 0{,}4\cdot10^{-7}$ i przy $H/4$ wynosi $+3{,}3\cdot10^{-7}$ od pomiaru (szacunek $H\to0$ $\approx +3{,}9\cdot10^{-7}$), więc odchyłka nie jest błędem kroku; energia 1S pozytonium zbiega z krokiem tylko liniowo, 2S kwadratowo [930]. Na orbicie swobodnej pozytonium błąd energii jest drugiego rzędu, ale około 18 razy większy, a orbita się grzeje przez niedopasowanie pracy opóźnionego pola elektrycznego i zwrotu członu $1/c^3$; żadna pojedyncza siła go nie usuwa, więc błąd pierwszego rzędu powstaje w blokadzie [931]. W blokadzie nie niosą go poprawki zegarów: wyłączenie RCOR, CHIR lub PCOR przesuwa poziom 1S o stałą niezależną od kroku (od −0,08 do +0,26 µeV), a zmiana energii przy połowieniu kroku zostaje (−0,53 do −0,56 µeV wobec −0,56 µeV), więc źródłem jest schemat pola albo zdarzenie blokady [932]. Nie jest nim też zapis źródła pola na początku kroku: zapis w środku kroku przesuwa poziom o ok. 0,01 µeV i zostawia zmianę przy połowieniu kroku (−0,548 wobec −0,556 µeV), choć w wodorze zbija zależność fazy zegara pola od kroku [933]. Nie jest nim też chwila dotarcia zapisu do pola (zaokrąglenie do najbliższej granicy kroku zmienia poziom o mniej niż 0,001 µeV); nieinterpolowany pozostaje skok fazy zegara χ w punktach zwrotnych [934]. Próba skrócenia kroku do chwili zwrotu była zaburzona, bo zwrot w perycentrum pokrywa się z zdarzeniem końca obiegu, interpolowanym przy założeniu równych kroków [935]. Po poprawieniu tej interpolacji (kontrola bez skracania kroku: ≤ 0,0005 µeV; wodór z powrotem w bazie) skok fazy χ tuż za zwrotem przesuwa poziom pozytonium o 0,02–0,07 µeV, a zmiana przy połowieniu kroku zostaje (×1,04 w p-Ps, ×1,11 w o-Ps) — błąd pierwszego rzędu leży w ciągłej części blokady albo w granicy κ → 0 [936]. Rozkład po fazie obiegu pokazuje, że krok zmienia amplitudę siły ψ jednakowo w całym obiegu (rząd 2, jak odchylenie J blokady od 1), a zmiana energii −0,56 µeV jest sumą przesunięcia J wzdłuż odniesienia Sommerfelda (−1,09 µeV) i zmiany poziomu przy własnym J (+0,53 µeV) [937]. Trzeci krok (H/4) pokazuje, że energia zbiega z rzędem 0,91, część położenia z rzędem 2,19, a poziom przy J = 1 niemonotonicznie; dokładne dopasowanie dwóch rzędów do trzech kroków przypisuje cały błąd pierwszego rzędu (+1,26 µeV przy H) poziomowi przy własnym J, przy czym części drugiego rzędu położenia i poziomu (+1,63 / −1,73 µeV) się znoszą [938]. Czwarty krok (H/8) obala ten obraz: lokalny rząd rośnie do 2, a model z członami h² i h³ bez członu liniowego odtwarza cztery kroki do 0,001 µeV, więc błąd kroku jest asymptotycznie drugiego rzędu, a „rząd 1” był przedasymptotyczny; granica liczona najpierw w kroku, potem w κ, daje poziom 1S p-Ps +7,935, o-Ps +8,137 µeV [939]. Linia 1S–2S liczona tą procedurą (granica kroku przy każdym κ i q, potem κ, potem q; 2S zbiega z rzędem 2) wynosi dla o-Ps 1 233 607 645,844 MHz (243,020914 nm, 5,10179129 eV), +3,48·10⁻⁷ od pomiaru Fee i in. (1993), przy niepewności rachunku ok. 0,4 MHz — odstęp jest własnością modelu, nie błędem kroku [940]. Rozkład pokazuje, że prawie cały odstęp (+449 z +429 MHz, przy reszcie silnika +12 MHz i przesunięciu stanu blokady −42 MHz) to energia dynamiki blokady przy własnym momencie pędu, jednakowa w p-Ps i o-Ps i 60–130 razy mniejsza w wodorze [941]. Wyłączanie członów pokazało, że ta energia nie pochodzi z reakcji promieniowania (zmiana ≤ 0,002 µeV), a jest około jednoprocentową resztą znoszenia się członu kanonicznego w działaniu blokady (bez niego część dynamiczna rośnie 97 razy w 1S i 12 razy w 2S); bez zwrotu wzajemnego członu Liénarda–Wiecherta blokada pozytonium 1S w ogóle nie istnieje [942]. Sam człon kanoniczny skaluje się od pozytonium do wodoru dokładnie jak jego wzór (8·m/M, do 0,2 %) i nie zależy od kroku całkowania; część dynamiczna to w pozytonium ok. 1 % (1S) i 9 % (2S) tego członu plus reszta rzędu 0,05 µeV, widoczna dopiero w wodorze [943]. Etap relatywistyczny zamknięto bramką na obecnym programie: w wodorze energia stanów 1S i 2S zgadza się z wzorem Sommerfelda do 0,17 %, a tempo precesji orbity do 0,12 %; dalsze rozkładanie resztek pozytonium odłożono do etapów, w których człon Darwina ma pochodzić z dynamiki [945]. Pierwszy krok w tę stronę: poprawkę Darwina stanów S (z członem kontaktowym dwóch ciał) dostajemy z dynamiki, cofając fazę zegara ψ o π/C² przy każdym przejściu przez perycentrum — blokada przesuwa działanie o α²/2, a zależność 1/n³ wynika z liczby przejść na jednostkę czasu; w wodorze daje to 175,085 GHz (1S) i 21,902 GHz (2S) wobec 175,093 i 21,887 GHz, stosunek 2S/1S zgodny z 1/8 do 0,1 %, a linia 1S–2S z Darwinem z dynamiki różni się od pomiaru o 4–5·10⁻⁹; współczynnik π/C² pozostaje wejściem, a wybór stanów S — otwarty [946]. Wybór okazał się prosty: kontakt dostaje tylko orbita, której średni moment pędu w obiegu jest mniejszy niż 1, czyli klasyczny moment l = L − ½ jest zerowy; stan 2P (L = 3/2) nie dostaje wtedy żadnego kontaktu i jego ruch jest bajt w bajt taki jak bez mechanizmu, a bez tego warunku przesunąłby się tak samo jak 2S [947]. Sam moment pędu nie jest jednak wpisany: zegar radialny χ, którego blokada wymusza $J_r = n_r + \tfrac12$, przyciąga $L$ do $l + \tfrac12$ ze startów odległych o 0,1–0,3, z wygaszeniem libracji ponad 300-krotnym i bez naruszenia blokady $J$; starty dalekie (pośrodku między ½ a 3/2) zmierzają do celu, ale w czasie biegu go nie osiągają [948]; przy czterokrotnie dłuższym biegu osiągają go wszystkie, a tempo przyciągania jest liniowe w sile pola χ (czas wychwytu $\propto 1/q$) [949]. Pod nieobecność χ moment pędu dryfuje; dryf znika po wyłączeniu prowadzenia ψ, nie zależy od kroku całkowania i nie znika przy $L = l + \tfrac12$ — jest to moment siły ψ (składowa styczna gradientu pola), który χ musi równoważyć [950]. Sprawdzona dosłownie bramka kwantowania L pokazuje, że każdy rzeczywisty wychwyt kończy się przy $L = l + \tfrac12$, a stan $n = 1$, $L = \tfrac12$ nie spada przez cztery czasy wychwytu; orbita kołowa i prawie kołowa ($e \le 0{,}1$) pozostaje jednak przy $L = n$, bo bez punktów zwrotnych zegar χ nie ma fazy, a część startów nie zdąży w $1{,}6\cdot10^5$ j.a.; energia bez pól opóźnionych równa się energii Bohra przy faktycznym $J$ do $5\cdot10^{-6}$, niezależnie od $L$ [952]. Gdy warunek początkowy spełnia warunek Maslova dla ruchu radialnego, $J_r \ge \tfrac12$ (orbita kołowa wykluczona), moment pędu blokuje się przy $L = l + \tfrac12$ w 11 z 12 startów w każdym kanale wodoru i pozytonium, przy $n = 2$ osiągając oba stany, $2P$ ($L = \tfrac32$, $J_r = \tfrac12$) i $2S$ ($L = \tfrac12$, $J_r = \tfrac32$), a stan $n = 1$, $L = \tfrac12$ trwa ponad cztery czasy wychwytu [953]. Energia tych stanów bez pól opóźnionych równa się energii Bohra przy faktycznym działaniu $J$ do $4{,}6\cdot10^{-6}$ i nie zależy od $L$; z tym etap kwantowania $L$ jest zamknięty [954]. Rozszczepienie nadsubtelne stanów $S$ powstaje w dynamice, gdy sprzężenie spinu ma postać skoku fazy zegara $\psi$ na perycentrum, $\Delta J = \tfrac23 g_p g_e \mu^2/(m_p m_e C^2)\,\langle\mathbf S_1\cdot\mathbf S_2\rangle$: blokada przenosi skok na działanie $J$ do $0{,}3\,\%$, a rozszczepienie wynosi $1\,420{,}637$ MHz dla $1S$ ($+1{,}6\cdot10^{-4}$ od pomiaru) i $177{,}238$ MHz dla $2S$ ($-1{,}8\cdot10^{-3}$), w stosunku $1/8$ do $0{,}2\,\%$; w pozytonium ten sam człon daje $0{,}571$ zmierzonego rozszczepienia, czyli część kontaktową bez anihilacji wirtualnej [955]. Ten sam zegar daje znak i rząd struktury subtelnej: faza Thomasa–BMT w stanie $2P$ przeniesiona przez blokadę na energię rozdziela $j = \tfrac32$ i $j = \tfrac12$ o $9\,703$–$9\,762$ MHz, czyli $0{,}885$–$0{,}890$ zmierzonego odstępu, ze znakiem Diraca; brak to dokładnie czynnik $8/9$ między klasyczną średnią $\langle r^{-3}\rangle = 1/(n^3L^3)$ przy $L = l + \tfrac12$ a kwantową $1/(n^3\,l(l+\tfrac12)(l+1))$ [956]. Gdy tę kwantową średnią wprowadzić jako czynnik $(l+\tfrac12)^2/(l(l+1)) = 9/8$ w fazie spin–orbita stanów P, odstęp wynosi $10\,925$ i $10\,993$ MHz dla dwóch stanów nadsubtelnych, a ich średnia $10\,959$ MHz różni się od pomiaru $10\,969{,}045$ MHz [Hagley i Pipkin 1994] o $-9\cdot10^{-4}$; czynnik jest jednak wejściem, nie wynikiem, a blokada przenosi fazę liniowo tylko do około $10^{-3}$ [957]. Na tej podstawie etap struktury subtelnej uznano za zamknięty; analizy obu audytów odtwarzają się bajtowo z archiwów biegów [958]. W wersji quasi-trójwymiarowej, w której płaszczyzna orbity obraca się, a spin jest wektorem, ten sam wychwyt zachodzi dla $n = 2$ i dla parapozytonium, ale w stanie $n = 1$ wodoru ze spinem pochylonym o $60^\circ$ moment orbitalny po wychwycie powoli opuszcza wartość $\tfrac12$, choć blokada nadal trzyma całkowite $J$; płaski wynik nie przenosi się więc bez zmian na stany z precesją płaszczyzny [959]. Rozdzielenie pokazuje, że przyczyną nie jest pochylenie spinu ani obrót płaszczyzny, lecz siła spin–orbita w ruchu orbity, która drugi raz liczy energię zapisaną już w fazie zegara [960]. Gdy energia spin–orbita działa tylko przez fazę, a płaszczyzna orbity jedynie obraca się wokół całkowitego momentu, precesja spinu i płaszczyzny zgadza się z równaniem Bargmanna–Michela–Telegdiego do $7\cdot10^{-4}$, a wychwyt przy $L = l + \tfrac12$ zachodzi we wszystkich ośmiu stanach, także po obrocie płaszczyzny o kilkanaście radianów [961]. W pozytonium brakująca część rozszczepienia stanu podstawowego to wirtualna anihilacja, która przesuwa tylko stan trypletowy; wprowadzona jako druga faza kontaktowa ze współczynnikiem jednofotonowej anihilacji daje odstęp orto–para $203\,058$ MHz wobec zmierzonego $203\,389{,}10$ MHz [Ritter i in. 1984], czyli $-1{,}6\cdot10^{-3}$ [962]. Z tą częścią spinową stanów S, liczoną z dynamiki zamiast importu, linia $1S$–$2S$ ortopozytonium wynosi $1\,233\,608\,123$ MHz wobec zmierzonego $1\,233\,607\,216{,}4$ MHz [Fee i in. 1993], czyli $+7\cdot10^{-7}$; wynik ten jest jednak po fakcie, bo zarejestrowana definicja przesunięcia mierzyła poziom względem Bohra przy faktycznym $J$ i nie widziała części spinowej, która w modelu działa właśnie przez $J$ [963]. W stanie $n = 2$ pole dipola magnetycznego partnera, dodane do precesji Thomasa–BMT, daje sprzężenie spin–spin bez importu; przedział $2^3S_1 \to 2^3P_2$ wychodzi $9\,682$ MHz wobec zmierzonego $8\,627{,}94$ MHz [Sheldon i in. 2023], czyli $1{,}12$ pomiaru, przy czym klasyczna orbita w płaszczyźnie prostopadłej do spinów daje część tensorową około $5/2$ razy za dużą [964]. W modelu wektorowym, w którym spin trypletu jest pochylony do momentu orbitalnego pod kątem wynikającym z $|\mathbf L + \mathbf S|^2 = J(J+1)$, a płaszczyzna orbity precesuje bez dodatkowej siły, trzy przedziały $2^3S_1 \to 2^3P_J$ wychodzą w kolejności pomiarów: $\nu_0 = 17\,886$ MHz wobec $18\,501{,}02$ MHz [Gurung i in. 2020] (0,97), $\nu_1 = 15\,321$ MHz i $\nu_2 = 11\,219$ MHz (1,30 pomiaru); kąt jest importem, a klasyczna długość spinu połowi sprzężenie spin–orbita w stanie $J = 2$ [965]. Etap pozytonium uznano za zamknięty; analizy czterech audytów tego etapu odtwarzają się bajtowo z archiwów biegów [966]. Przed etapem przejść przejrzano wcześniejsze wyniki: pole z częstością własną daje dudnienie dokładnie przy różnicy poziomów i regułę wyboru, a jego natężenie osiąga tempo kwantowe przy szerokości pierścienia bliskiej obecnemu jądru; klasyczny szum punktu zerowego zachowuje się natomiast jak promieniowanie cieplne i nie daje wykładniczej statystyki emisji, dlatego jako mechanizm przejścia wybrano zarodek pierścienia niższej orbity [967]. W pierwszym pomiarze kopia pola z częstością własną, do której wstrzyknięto zarodek stanu $1s$, promieniuje dokładnie przy różnicy energii poziomów modelu (do $4\cdot10^{-4}$), a tempo z amplitudy dudnienia daje czas życia $2p$ wodoru $2{,}26$ ns wobec zmierzonych $1{,}600$ ns [Bickel i Goodman 1966]; tempo zależy jednak od wielkości i orientacji zarodka, a przejście $2s \to 1s$, w kwantowej teorii wzbronione, wychodzi silniejsze niż $2p \to 1s$ [968]. Uśrednienie po ośmiu orientacjach zarodka przy najmniejszym zarodku daje element dipolowy $0{,}73$ wobec kwantowego $0{,}745$ i czas życia $1{,}66$ ns, ale wartość ta nie jest jeszcze zbieżna z wielkością zarodka, a różnica między kanałami spinowymi pozytonium (czynnik $0{,}38$) nie pochodzi z orientacji — prawdopodobnie kopia niesie fazę spinową zegara, której promieniowanie dipolowe nie powinno widzieć [969]. Czyste dudnienie, wydzielone przez parę zarodków o przeciwnych znakach, okazało się liniowe w zarodku do $10^{-4}$; daje element dipolowy $0{,}64$ i czas życia $2p$ wodoru $2{,}16$ ns ($1{,}35$ pomiaru), a wcześniejsze $1{,}66$ ns było artefaktem odejmowania tła w mocy; różnica kanałów pozytonium pozostaje także wtedy, gdy kopia niesie wyłącznie fazę orbitalną [970]. W dynamice tempo $A$ odczytane z dudnienia kopii, użyte w momencie siły zachowującym działanie radialne $J_r = J - L$, sprowadza orbitę ze stanu $(n, L) = (2, \tfrac32)$ do $(1, \tfrac12)$, gdzie zatrzaskuje się blokada $n = 1$; energia oddana przez orbitę równa się energii linii do $2\cdot10^{-5}$, a czas zejścia jest liniowy w tempie (do $4\cdot10^{-4}$), lecz $1{,}14$ raza dłuższy od przewidywania logistycznego [971]. Bilans energii zejścia zamyka się do $0{,}25$ % — pozorny brak części pracy był artefaktem licznika — a czynnik $1{,}14$ tylko częściowo wynika z częstości Keplera użytej w momencie siły [972]. Przy zmianie prędkości światła ($c$ = 100, 137, 200) tempo zejścia skaluje się jak $\omega^3|d_{12}|^2/c^3$ z wykładnikiem $1{,}07$ (wodór) i $1{,}02$ (ortopozytonium), lecz sam element dipolowy zależy od tego, w której chwili zapisano zarodek stanu $1s$ — wartość czasu życia nie jest więc jeszcze niezależna od przygotowania [973]. Przyczyna okazała się konstrukcyjna: przy zegarze równym działaniu $\oint p\,dx$ dodanie do fazy zapisu czynnika $E\,t$ liczy energię drugi raz, przez co zapis stanu $n = 1$ (przyrost fazy $\pi$ na obieg) się znosi, a zapis $n = 2$ (przyrost $2\pi$) nie; liczby tempa z zarodkiem $1s$ są do powtórzenia z poprawioną kopią [974]. Po poprawce element dipolowy przestaje zależeć od chwili zapisu zarodka (rozrzut poniżej $2\%$) i od kanału spinowego, a czas życia stanu $2p$ wodoru wynosi $2{,}06$ ns wobec zmierzonego $1{,}600$ ns, czyli zgadza się co do rzędu; przejście $2s \to 1s$ pozostaje jednak dozwolone, więc reguła $\Delta l = \pm 1$ wymaga osobnej konstrukcji [975]. Wartość ta nie jest jednak jeszcze przewidywaniem: zależy niemonotonicznie od szerokości jądra, którym kopia rozmywa ślad orbity (czas życia $2p$ od $1{,}03$ do $1{,}56$ pomiaru), a model nie ma zasady wyboru tej szerokości; stosunek pozytonium do wodoru ($4{,}53$ zamiast $4$) od niej nie zależy [976]. Na własnej, drobniejszej siatce kopii obie osobliwości okazują się artefaktem siatki: zależność od jądra staje się monotoniczna, stosunek pozytonium do wodoru wraca do $4$, a przy jądrze $a_0/(2\mu)$ czas życia $2p$ wodoru wynosi $1{,}568$ ns ($0{,}98$ pomiaru); granicy przy jądrze dążącym do zera jednak nie ma, więc zgodność dotyczy wybranej skali wygładzenia, nie wolnego od parametrów przewidywania [977]. Wybór bez nowego parametru — kopia rozmyta tym samym jądrem co pole prowadzące — daje na drobnej siatce czas życia $2p$ wodoru $1{,}503$ ns ($0{,}94$ pomiaru) i dokładne skalowanie pozytonium ($4{,}02$); krzywa w funkcji szerokości jądra jest jednak niemonotoniczna, więc odporność tej liczby na siatkę i obcięcie jądra pozostaje do sprawdzenia [978]. Sprawdzenie to wypada pozytywnie: dwukrotnie drobniejsza siatka kopii i obcięcie jądra na $5\sigma$ zmieniają kwadrat elementu dipolowego o mniej niż $10^{-3}$, a czas życia $2p$ wodoru pozostaje $1{,}502$ ns ($0{,}94$ pomiaru), co zamyka drugą bramkę toru promieniowania [979]. Z tą kopią samo zejście $2p \to 1s$ jest samospójne: tempo liczone w biegu równa się zmierzonemu statycznie do $0{,}8\%$, a czas życia wynikający z dynamiki wynosi $1{,}672$ ns ($1{,}045$ pomiaru); pozostaje czynnik $1{,}1$ samej dynamiki zejścia, wspólny dla wodoru i pozytonium [980]. Reguła $\Delta l = \pm 1$ nie wynika jednak z samej fazy kopii: przy fazie kątowej $l\theta$ ($l = L - \tfrac12$) przejście $2s \to 1s$ pozostaje $2{,}4$ razy silniejsze niż $2p \to 1s$, bo stan $s$ modelu jest pojedynczą elipsą z ogniskiem w środku, która w czasie pamięci pola praktycznie nie precesuje i nie ma symetrii kątowej stanu $l = 0$; zarazem czas życia $2p$ zależy od konstrukcji fazy kopii ($0{,}60$ pomiaru przy fazie kątowej wobec $0{,}94$ przy fazie działania) [981]. Symetrię stanu $s$ można wprowadzić jawnie jako średnią kopii po fazach precesji — długiej pamięci pola, której dynamika modelu nie osiąga, bo obniżenie $C$ psuje blokady, a przy $C = 137$ okres precesji $2s$ to około $5\cdot10^5$ j.a. — i wtedy przejście $2s \to 1s$ znika ($10^{-8}$ względem $2p$), a czas życia $2p$ wodoru wynosi $0{,}87$ pomiaru; konsekwentne uśrednienie także stanu $2p$ przy fazie działania daje jednak $2{,}27$ pomiaru, więc reguła i czas życia nie wynikają jeszcze z jednej konstrukcji kopii [982]. Konstrukcja jednolita dla wszystkich stanów — faza kątowa $l\theta$ i średnia po precesji — daje regułę $\Delta l$, ale czas życia $2p$ wodoru $0{,}35$ pomiaru; w sześciu konstrukcjach kopii przy tej samej dynamice czas życia rozciąga się od $0{,}35$ do $2{,}27$ pomiaru, więc zgodność $0{,}94$ jest własnością jednej z nich, a brakującym składnikiem jest radialna fala stojąca stanu [983]. Dodanie tej fali w przybliżeniu WKB, $\cos(S - \pi/4)$ z działaniem radialnym od perycentrum, daje poprawną liczbę węzłów ($0$, $0$, $1$ dla $1s$, $2p$, $2s$), ale zmienia element $2p \to 1s$ tylko o $1{,}2\%$, bo stany bez węzłów niosą prawie stały czynnik; nadwyżka elementu dipolowego ($1{,}70$ wartości QM) pochodzi z profilu amplitudy kopii, a czas życia $2p$ w siedmiu konstrukcjach przy tej samej dynamice rozciąga się od $0{,}34$ do $2{,}27$ pomiaru [984]. Czynnik około $1{,}1$, o który zejście wydawało się wolniejsze od tempa promieniowania [971, 980], okazuje się brakiem w odniesieniu początkowej fazy, w której populacja dolnego stanu jest ograniczona progiem; z poprawnym odniesieniem zejście nadąża za tempem z kopii do $2{,}5\%$, a czas życia $2p$ z pełnej dynamiki ($0{,}92$ pomiaru) równa się statycznemu do $2{,}4\%$ [985]. Etap toru promieniowania zamykamy z warunkami: częstość, skalowanie tempa z $c$, zejście do blokady $n = 1$, bilans energii i czas życia $2p$ w $10\%$ pomiaru przy najprostszej konstrukcji kopii są wynikami modelu, a zależność czasu życia od konstrukcji kopii i reguła $\Delta l$ (tylko przy jawnej symetrii stanu $s$) przechodzą do etapu budowy stanów [986]. Zestawienie etapów z silnikiem pokazuje, że prototyp pola lokalnego wyprowadza z dynamiki część wielkości, które silnik importuje (wybór torusa, energię Sommerfelda, poprawkę Darwina stanów $S$, przejście promieniste), ale z dokładnością o jeden do trzech rzędów mniejszą; jedynym elementem spełniającym kryterium przeniesienia jest Darwin stanów $S$ jako skok fazy przy perycentrum [987]. Bliższe sprawdzenie odbiera i ten wyjątek: energia ze stałego przesunięcia działania $\alpha^2\hbar/2$ jest algebraicznie równa kontaktowi Darwina używanemu w silniku dla każdej pary, a wielkość skoku wzięto z wyniku Darwina, więc przeniesienie nie zmieniłoby liczb ani nie usunęło importu; prototyp pola lokalnego pozostaje dowodem offline [988]. Pytania o stan przekazane przez tor promieniowania nie mają dziś planu; spośród konstrukcji stanu sprawdzonych wcześniej tylko stan jako mod pola daje regułę wyboru (z całek kątowych) i tempo przejścia (Fermi do $0{,}2\%$) z jednego obiektu, kosztem bazy modów, którą silnik importuje jako funkcje falowe [989]. Pierwszy krok planu opartego na tej konstrukcji pokazuje jednak, że równanie pola dające mody z fazą Maslowa i długością Langera jest postacią przyjętą (równoważną Schrödingerowi), a stacjonarny ślad orbity w polu lokalnym pokrywa się z modami 1s, 2s, 2p tylko w $0{,}69$ / $0{,}17$ / $0{,}61$ (po jawnej symetrii $0{,}75$ / $0{,}81$ / $0{,}95$); kształt stanu nie wynika więc z dynamiki pola lokalnego, a elementy macierzowe pozostają importem [990]. Zestawienie całej drogi pola lokalnego (punkt 5.3) pokazuje, że importy prototypu leżą dokładnie tam, gdzie leżą importy silnika [991]. W samym silniku wszystkie reszty wobec pomiarów większe niż niepewność (nadsubtelna 1s i 1S–2S pozytonium, przedziały $n=2$, przesunięcie Lamba i 1S–2S wodoru) pochodzą z brakujących poprawek QED wyższych rzędów, a otwarte wątki klasyczne dotyczą tylko ścieżki pomiarowej [992]. Odchyłka orbity od szczebla po fotonie na ścieżce mechanicznej ma dwa źródła: w pozytonium maleje z kwadratem tempa wypłaty okna (do $3\cdot10^{-8}$), w wodorze i mionie zostaje podłoga niezależna od tempa ($\sim10^{-4}$ i $\sim2\cdot10^{-5}$), rosnąca z masą jądra [849]. Rozbicie bilansu energii między fotonami przypisuje tę podłogę niemal w całości (96–99 %) niedopasowaniu drobnych przyrostów fotonu: błąd jest systematyczny na przyrost i rośnie z masą układu (wodór $-7\cdot10^{-9}$, mion $-2\cdot10^{-9}$, pozytonium $\sim10^{-12}$ w $n$), co wskazuje na zaokrąglenie przy energii spoczynkowej jądra [850]. Liczenie przyrostu w zmiennych nadwyżkowych (energie kinetyczne w układzie środka masy, funkcja Källéna bez odejmowań przy $Mc^2$) zmniejsza błąd przyrostu z $\sim10^{-7}$ do $\sim10^{-15}$ w $n$ i usuwa podłogę: dryf w wodorze spada 44-krotnie, a w mionie i pozytonium zostaje tylko składnik zależny od tempa wypłaty [851]. Ten rachunek jest domyślny; obserwable produkcji i walidacja pozostają przy tym bajt w bajt identyczne, więc zmiana działa wyłącznie na oknach wypłaty ścieżki mechanicznej [852]. Mapa kodu pokazuje, że postać sprzężenia spin–orbita wpływa na drukowaną obserwablę produkcji tylko w jednym miejscu — energii w punkcie zwrotnym estymatora zapadania pozytonium, w postaci czysto magnetycznej (zerowej dla p-Ps) — a struktura subtelna nie jest nigdzie liczona podwójnie [853]. Dodanie członu Thomasa w tym miejscu (−25 % energii spin–orbita) nie zmienia czasów życia: p-Ps pozostaje bajt w bajt, a o-Ps ma ten sam czas zapadania i czas życia, bo żadna trajektoria nie kończy się na barierze Comptona, a czas życia liczy się z gęstości kontaktowej [854]. Brak czasu zapadania przy starcie z n = 2 nie jest fizyczny: bieg z ciągłą reakcją startuje wtedy z promienia stanu n = 2, kończy się normalnie i jest odrzucany przez test promienia startu, a wzór zamknięty dla orbity kołowej, z którym porównuje się ten czas, nie pasuje do eliptycznego przygotowania L = (l + ½)ħ [855]. Po zmianie definicji — przejście od przygotowanego promienia startu — o-Ps od n = 2 ma pełny pomiar zapadania (16/16, 0,5655 ns) i obserwable laboratoryjne zgodne z pomiarem czasu życia (KS p = 0,94), a przy starcie kołowym integrator odtwarza wzór zamknięty do 0,945–1,000 [856]. Przy domyślnym, eliptycznym przygotowaniu (\(e_0=0{,}866\) przy n = 1, 0,661 przy n = 2) dipolowy odpowiednik wzoru Petersa — orbita kołująca się z zachowanym \(a(1-e^2)/e^{4/3}\) — wyjaśnia większość rozbieżności: zmierzony czas to 0,83–0,89 (n = 1) i 0,916 (n = 2) tego wzoru, tak samo w p-Ps i o-Ps; reszta ok. 8 % przy n = 2 jest orbitalna, nie spinowa, i — jak pokazuje wydruk przebiegu orbity punkt po punkcie — pochodzi z ziarnistości przeskoku orbit: strata na obieg zgadza się z mocą Larmora do 0,5 %, a deficyt czasu powstaje w kilku pierwszych skokach po ok. 10⁵ obiegów, w których czynnik mimośrodu spada 1,4 raza, podczas gdy czas liczony jest z tempa z początku skoku [857, 858]. Ograniczenie skoku do ok. 2 % zmiany czynnika mimośrodu usuwa tę resztę — przy n = 2 zmierzony czas to 0,997 wzoru eliptycznego w p-Ps i o-Ps — kosztem ok. 3,5 raza dłuższego biegu [859]. Ten sam efekt bez dodatkowego kosztu daje liczenie czasu i momentu pędu w obrębie skoku wzdłuż niezmiennika orbity kołującej się: przy n = 2 zmierzony czas to 1,005 (p-Ps) i 1,006 (o-Ps) wzoru eliptycznego, a nadwyżka 0,5 % odpowiada stracie na obieg 0,995 strat Larmora [858, 860]. Ten sposób liczenia skoku jest od audytu 861 domyślny [861]. Importem zasady I zostają warunek na orbitę (wybór torusa), którego pole nie daje [743–747],
i wybór polaryzacji Schwingera dla spinów [731].
W zmiennych Kustaanheimo–Stiefela ruch Keplera to cztery oscylatory z więzem, $\sum_i(n_i+\tfrac12)=2n$,
więc połówka Langera $(l+\tfrac12)\hbar$ jest tą samą fazą Maslowa ½ co połówka radialna, a nie
poprawką doraźną [630].

- Pętle działania: $\oint p\,dq=(k+\tfrac12)h$, co daje całkowite $n$ i długości Langera $|\mathbf L|=(l+\tfrac12)\hbar$ [462].
- Długości momentów: $|\mathbf S|=(S+\tfrac12)\hbar$, $|\mathbf J|=(J+\tfrac12)\hbar$, $|\mathbf F|=(F+\tfrac12)\hbar$, $k=j+\tfrac12$ [462, 515, 520].
- Mod pola: odstęp $\hbar\omega_{\rm mod}$ na foton, czyli $E/\omega=\hbar$ dla modu $(s,m)$. Mod zabiera $s\hbar$ działania i $m\hbar$ momentu pędu [408, 592]. Z EBK oscylatora pola bierzemy **tylko odstęp**; człon $\tfrac12\hbar\omega$ (pole punktu zerowego) jest opcją, odrzuconą dynamicznie [387, 465].
- Trójkąt długości dla fotonu $j$: $|L_l-L_{\rm ph}|\le L_{l'}\le L_l+L_{\rm ph}$, $L_{\rm ph}=(j+\tfrac12)\hbar$; potrzebny dla E2, gdzie zabrania $s\to s$ [598].

### Zasada II — elementy macierzowe (korespondencja Borna)

- Wielkość przejścia liczy się w punkcie środkowym, $L_m=l_>$. Pochodna po działaniu staje się różnicą między sąsiednimi punktami środkowymi [519, 594]:
  $\langle r^{-3}\rangle_B=\dfrac{\mu k}{L\hbar}\big[\langle r^{-2}\rangle(L-\tfrac\hbar2)-\langle r^{-2}\rangle(L+\tfrac\hbar2)\big]=\dfrac{1}{a^3n^3\,l(l+\frac12)(l+1)}$, czyli QM do $2\cdot10^{-15}$.
- Kwadraty stają się iloczynami wartości na obu końcach: $L^2\to(L_l-\tfrac12)(L_l+\tfrac12)=l(l+1)\hbar^2$, a $|c|^2\to c_ic_f$ (średnia geometryczna wag Zeemana; $\sqrt{P_T}$ Zeemana pary) [518, 539, 594].
- Człon porządku $(\mathbf S\cdot\mathbf L)^2\to(\mathbf S\cdot\mathbf L)(\mathbf S\cdot\mathbf L+\tfrac12)$ w $\langle(\mathbf S\cdot\hat{\mathbf r})^2\rangle$ to jedyna część spoza zasady punktu środkowego [521, 594]. Daje $\langle S_{12}\rangle(^3P_0)=-4$ dokładnie. Suma Heisenberga–Kramersa odtwarza go tylko asymptotycznie, z resztą $\sim\hbar^2/4L^2$ [595].
- Energia poziomu ponad Bohrem to klasyczny Breit–Pauli policzony regułami Q i B [532, 590]. Dla trypletu P Ps $E_J=a\langle\mathbf L\cdot\mathbf S\rangle_J+b\langle S_{12}\rangle_J$, gdzie $a=(2g-1)k\hbar^2\langle r^{-3}\rangle/(2m^2c^2)$ i $b=(\mu_0/4\pi)\mu^2\langle r^{-3}\rangle$; dla par o różnych masach $F(L_l)+(g-1)[F(k\hbar)-F(L_l)]$. Wynik równa się wartości oczekiwanej QM operatorów BP do $3\cdot10^{-4}$ [590].
- Tempo $\Delta l=-1$ to liczba kwantów modów współbieżnych na orbicie Langera, $\Gamma=\sum_sP_{s,+}/(\hbar s\Omega)$ [409, 432].
- Tempo $\Delta l=+1$ (stany $s$, kanały w górę z $l\ge1$, wychwyt) liczy się z modu przeciwbieżnego w punkcie środkowym $n_m=(n+n')/2$, $L_m=l_>$, z wagą [560, 579, 584, 585]:
  $A=w\,\tfrac23\,\omega^3|c_s^{(m)}|^2/c^3$, przy czym $w=2l_>/(2l+1)=L_m/L_l$ to kątowy czynnik QM względem granicy klasycznej $\tfrac12$.
- Podział tempa $\Delta l=-1$ na kanały $n'$ pochodzi z punktu środkowego w średniej geometrycznej, $n_m=\sqrt{nn'}$; rozgałęzienia p, d, f wychodzą w 0,016 od QM [599, 613].
- E2 stanów $s$ to mod przeciwbieżny $m=-2$ kwadrupola w punkcie środkowym, z $P=\omega^6q_Q^2|C_s|^2/(40c^5)$ [583]. Od [736] tempa E2 wszystkich stanów z elementu $r^2$ fali EBK: $A=kq_Q^2\omega^5G(R_2a^2)^2/(90\hbar c^5)$, $G=6(2l'+1)\left(\begin{smallmatrix}l&2&l'\\0&0&0\end{smallmatrix}\right)^2$.

### Zasada III — prawdopodobieństwa (reguła Borna)

- Wybór stanu przy powstaniu: $p_k=|\langle k|\psi_{\rm koh}(\hat{\mathbf L},\hat{\mathbf s}_1,\hat{\mathbf s}_2)\rangle|^2$, czyli rzut stanu koherentnego klasycznej konfiguracji na stany stacjonarne QM. Konfiguracja jest następnie obracana do basenu wylosowanej etykiety [547, 591, 619]. Rzut jednego momentu na oś jest szczególnym przypadkiem tej reguły.
- Wybór $J'$ trypletu przy fotonie E1 ($l,l'\ge1$): $P(J')\propto(2J'+1)\{l\,J\,1;J'\,l'\,1\}^2$, ten sam mechanizm co przy powstaniu [631].
- Kanał wolnych spinów: $P_S=(1-\hat{\mathbf s}_1\cdot\hat{\mathbf s}_2)/4$ [421].
- Stany własne pola: hamiltonian $2P$ (12×12: $\sum_JE_JP_J$ + Zeeman) i $1S$ (Breit–Rabi); po fotonie E1 stan spinowy to $\mathrm{Tr}_L|k\rangle\langle k|$ [547, 601].
- Wybór modu i kanału fotonu jest proporcjonalny do liczby kwantów modu.
- Chwila zdarzenia bez pamięci przy stałym tempie: $P(t)=e^{-\Gamma t}$, z progiem $\mathrm{Exp}(1)$ dla fotonu, anihilacji i wychwytu [561].

### Zasada IV — punkt $r=0$

- Gęstość kontaktu stanu $s$ to granica $l\to0$ członu odśrodkowego reguły B w klasycznym bilansie sił $\langle V'\rangle=\langle L^2/\mu r^3\rangle$ [593]:
  $n_{QR}=\dfrac{1}{2\pi}\lim_{L\to\hbar/2}\dfrac{(L^2-\hbar^2/4)\langle r^{-3}\rangle_B}{\hbar^2}=\dfrac{\hbar}{2\pi a^3n^3L}=|\psi_{ns}(0)|^2$. Importem zostaje liczba $1/(2\pi)$ i umieszczenie tej granicy w $r=0$.
- $L$ w gęstości kontaktu jest $L$ kanonicznym, niosącym etykietę: $\mathbf L_{\rm kan}=\mathbf L_{\rm mech}+\Delta\mathbf J_{\rm ukr}$, a zachowane całkowite to $\mathbf L_{\rm kan}+\mathbf S$. Wtedy 1S osiągnięty kaskadą jest tym samym 1S co przygotowany: $\tau_{\rm o\text{-}Ps}$ ze startów 2p i 3d równa się startowi 1s do $2\cdot10^{-10}$ dla każdego $J'$ (sprawdzenie walidacji) [636, 637].
- Kontakt Fermiego w HFS przy $g=2$ jest dokładnie granicą $l\to0$ wzorów reguły B dla $l\ge1$ (wodór $16/3$, Ps $8/3$) [622]. Gęstość jest potrzebna tylko dla części anomalnej.
- Liczby QED z literatury dla temp anihilacji i HFS, do rzędu $\alpha^2$ i jednej pętli [575, 587, 620]:
  $\Gamma_p=4\pi r_e^2c\,n_{QR}\,f_p$, $\Gamma_o=\varepsilon_{\rm OP}\Gamma_p\,f_o/f_p$, $\varepsilon_{\rm OP}=\dfrac{4(\pi^2-9)\alpha}{9\pi}$,
  $f_p=1-\big(5-\tfrac{\pi^2}{4}\big)\tfrac\alpha\pi+2\alpha^2\ln\tfrac1\alpha+5{,}1243\big(\tfrac\alpha\pi\big)^2$,
  $f_o=1-10{,}286606\,\tfrac\alpha\pi-\tfrac13\alpha^2\ln\tfrac1\alpha+45{,}06\big(\tfrac\alpha\pi\big)^2$.
- Wirtualna anihilacja trypletu: $\Delta E=\hbar\Gamma_p/(2\alpha)=\dfrac{2\pi\alpha\hbar^3}{m^2c}\,n_{QR}$ [427].
- Jedna pętla HFS 1s Ps: $-\tfrac\alpha\pi\big(\tfrac89+\tfrac12\ln2\big)\alpha^4mc^2$ (Karplus i Klein), minus część anomalna $\alpha^4mc^2[(g/2)^2-1]/3$, którą model ma już w kontakcie magnetycznym [575].
- Prawo płaszczyzny $3\gamma$: $W(\hat{\mathbf n}|\boldsymbol\xi)\propto|\boldsymbol\xi|^2+|\boldsymbol\xi\cdot\hat{\mathbf n}|^2$ dla każdej polaryzacji trypletu. Z diagramów drzewowych do $5\cdot10^{-15}$; z QED zostaje tylko liczba 2 [587, 588].

### Czego zasady nie obejmują

**Wybór kanału E1 przy emisji jest klasyczny** [596–598] (rys. 1b). Warunek „$l'$ mieści się w $n'$” to istnienie elipsy Keplera, $L'\le n'\hbar$. Przy wartościach z zasady I daje on $l'\le n'-1$ w 17 545 kanałach bez wyjątku.

$\Delta l=\pm1$ to zawartość modów dipola orbity płaskiej: wokół $\hat{\mathbf L}$ występują tylko $m=\pm1$.

Przypadek $l=0$ wynika z tego, że reakcja promieniowania nie odwraca orbity. Przy długościach Langera odwrócenie jest równoważne złej parzystości $\Delta l$.

**Wejścia mierzone, a nie importy:** $\alpha$, masy, momenty magnetyczne, czynniki $g$ (od [724] CODATA 2022: $\alpha^{-1}=137{,}035999177$; wcześniej $\varepsilon_0$ z 2018 i obcięte $\hbar$ dawały $137{,}035999000$).

---

## 4. Zgodność z pomiarami

Wartości pochodzą z domyślnego silnika. W kolumnie „ocena” podajemy odchylenie od pomiaru,
a dla temp E1 wodoru od dokładnego QM.

### 4.1. Pozytonium

| obserwabla | model | pomiar | ocena |
|---|---|---|---|
| $\tau_{\rm p\text{-}Ps}$ | 125,161 ps | 125,14 ps [AG94] | $+0{,}015\,\%$ |
| $\tau_{\rm o\text{-}Ps}$ (start 1s) | 142,046 ns | 142,04 ns [V03] | $+0{,}006\,\%$ |
| $\tau_o/\tau_p$ (tempa) | 1134,9 | 1135,0 | $-0{,}01\,\%$; w rzędzie wiodącym $1/\varepsilon_{\rm OP}=1113{,}97$ |
| rozkład czasu rozpadu | wykładniczy (KS $p=0{,}90/0{,}99$) | wykładniczy | zgodny |
| HFS 1s | 203,381 GHz | 203,3942 GHz [I14] | $-6\cdot10^{-5}$; w rzędzie wiodącym $+0{,}62\,\%$ |
| 1S–2S | reszta $+11{,}68$ MHz [724] ($+15{,}62$ przed stałymi CODATA 2022 [720]; przed importem #24 $+1737{,}0$); rząd $\alpha^4$ = teoria do 0,03 MHz [629] | 1 233 607 216,4 MHz [F93] | $1{,}3\cdot10^{-8}$; reszta ≈ brakujące $\alpha^6$–$\alpha^7$ z [K04] |
| $2^3P_1-2^3P_0$ / $2^3P_2-2^3P_1$ | 5,4852 / 4,3856 GHz | 5,488 / 4,388 GHz [H93] | do $5\cdot10^{-4}$ |
| $\nu_J=E(2^3S_1)-E(2^3P_J)$ (o-Ps) | 18 496,12 / 13 010,90 / 8 625,26 MHz [720] | 18 501,02(61) [G20] / 13 012,42(1,67) [H93] / 8 627,94(95) MHz [S23] | $-4{,}90/-1{,}52/-2{,}68$ MHz; silnik − teoria [K04] $-2{,}1$ do $-1{,}5$ MHz ($\alpha^6$) |
| $2^3S_1-2^1P_1$ (p-Ps) | 11 183,90 MHz [720] | 11 180 MHz [L94] | $+3{,}90$ MHz |
| linia o-Ps $2p\to1s$ wobec 1S–2S | $-0{,}081/-0{,}058/-0{,}040$ meV ($^3P_{0,1,2}$) | — | w całości $\nu_J$ ($2P$ leży poniżej $2^3S_1$); reszta $-4{,}4$ µeV |
| gaszenie magnetyczne (niskie pole) | $\lambda_p/\lambda_o=1134{,}9$ | $1302\pm15\,\%$ [HMW55] | $0{,}86\sigma$ |
| liniowy Zeeman singletu | brak (bit w bit przy $\pm B$) | brak (QM) | zgodny [589] |
| płaszczyzna $3\gamma$: $\langle P_2(\hat{\mathbf n}\cdot\hat{\mathbf S})\rangle$ | $-0{,}041$ (1000 rozpadów) | QED $-0{,}05$ | w niepewności próby |
| korelacja CPT $\hat{\mathbf S}\cdot(\mathbf k_1\times\mathbf k_2)$ | $-0{,}0023\pm0{,}0175$ | QED 0 | zgodny |
| korelacja CP $(\hat{\mathbf S}\cdot\hat{\mathbf k}_1)(\hat{\mathbf S}\cdot\hat{\mathbf n}_{12})$ | $(+0{,}1\pm3{,}3)\cdot10^{-5}$ (generator, $6\cdot10^7$ losowań) | $0{,}0013\pm0{,}0022$ [Y10] | zgodny; zero z konstrukcji [623] |

### 4.2. Wodór

| obserwabla | model | odniesienie | ocena |
|---|---|---|---|
| $\tau(2p)$ | 1,6082 ns (od [734]; wcześniej 1,6747) | 1,600(4) ns [BG66]; QM 1,595 ns | $+0{,}5\,\%$, $+2{,}1\sigma$ (wcześniej $+4{,}7\,\%$, $\sim19\sigma$ — granica reguły tempa) |
| $\tau(3p)$ | 5,5848 ns | QM 5,269 ns; pomiar 5,58(13) ns [BG66] | $1{,}060\times$ QM |
| $\tau(np)$, $n=4..8$ | $1{,}009\times$ QM od [734] (wcześniej $1{,}061$–$1{,}062$) | QM (Gordon) | fala EBK [733]; wcześniej stały nadmiar 6 % [612] |
| $\tau(nd)$ / $\tau(nf)$, $n\le8$ | $1{,}02$–$1{,}03$ / $1{,}01$–$1{,}02\times$ QM | QM | — |
| $\tau(ns)$, $n=3..6$ | $0{,}977/1{,}016/1{,}066/1{,}123\times$ QM | QM | dryf z $n$ [560] |
| rozgałęzienie $3p\to2s$ / $4p\to2s$ | $0{,}139\pm0{,}019$ / $0{,}097\pm0{,}024$ (silnik) | QM 0,118 / 0,119 | zgodne [614] |
| rozgałęzienie w $J$ przy E1 ($j'$) | $=6j$ do $10^{-3}$ | QM | dokładne dla spinu ½ [610] |
| rozgałęzienie $F'$ przy $2p\to1s$ wodoru | 0/8, 5/19, 8/16, 0/21 (losowanie z wagą 6j [740], etykieta z księgi [741]) | QM 0, 1/3, 2/3, 0 | −0,65σ, −1,41σ; waga jest importem |
| $2P_{3/2}-2P_{1/2}$ | 10 968,705 MHz | 10 969,045(15) MHz [HP94, LP81] | $+0{,}34$ MHz = Lamb $P$ i odrzut |
| $2S_{1/2}-2P_{1/2}$ (Lamb) | 1058,29 MHz (import [721]) | 1057,8298(32) MHz [B19] | $+0{,}46$ MHz (+1,9 neV), $\alpha(Z\alpha)^6$ pominięte |
| 1S–2S (środek ciężkości) | reszta $-3{,}94$ MHz (import [721], stałe [724]) | 2 466 061 413,187 MHz [P11] | $1{,}6\cdot10^{-9}$; $\alpha(Z\alpha)^6$ pominięte (przed [724] $+3{,}94$, w tym $+7{,}9$ ze stałych) |
| HFS $2P_{1/2}$ | 59,169 MHz | 59,22(14) MHz [LJP75] | $0{,}37\sigma$ |
| HFS 1s | 1,420485 GHz | 1,420406 GHz [H70] | $+5{,}6\cdot10^{-5}$ |
| $g_J/g_s-1$, H 1s | $-17{,}70\cdot10^{-6}$ | $-17{,}709(13)\cdot10^{-6}$ [TR77] | w niepewności |

![Rys. 1. Kaskada E1 wodoru i płaszczyzna działań](rysunki/rys1_kaskada.svg)

**Rys. 1.** (a) Kaskada E1 wodoru dla $n\le4$, ze schematyczną skalą energii. Grubość
strzałki jest proporcjonalna do udziału kanału w QM (wzór Gordona). Niebieskie strzałki
to $\Delta l=-1$ (mod współbieżny, podział z punktu środkowego $\sqrt{nn'}$), pomarańczowe
to $\Delta l=+1$ (mod przeciwbieżny w punkcie środkowym). Liczby przy strzałkach podają
udział QM i udział silnika [613]; liczby przy poziomach to stosunek $\tau_{\rm silnik}/\tau_{\rm QM}$
[560, 612]. (b) Ta sama kaskada na płaszczyźnie działań $(|\mathbf L|,J)$. Szare odcinki
to przedziały $0\le L\le n\hbar$, w których istnieje elipsa Keplera. Punkty pełne to
długości Langera zasady I; punkty puste ($l=n$) leżą poza przedziałem. Foton E1 zabiera
$\hbar$ z $|\mathbf L|$ i $\Delta n$ kwantów $J$ (§2.5). Kanał $3d\to1p$ (linia czerwona)
wymagałby $L'=1{,}5\hbar$ przy $n'=1$. Takiej orbity nie ma, więc zakaz $l'\le n'-1$
wynika z klasyki (§3) [596]. Skrypt rysunku: `rysunki/rys1_kaskada.py`.

### 4.3. Rząd QED według obserwabli

Rząd QED w modelu zależy od obserwabli [620]:
- tempa anihilacji: do $\alpha^2$, łącznie z $\alpha^2\ln\alpha$;
- HFS 1s Ps: jedna pętla (człon $\alpha^6\ln\alpha$, $+0{,}019$ GHz, pominięty);
- poziomy: rząd wiodący $\alpha^4$; w Ps od [720] także blok $m\alpha^5$ niezależny od spinu (przesunięcie Lamba Ps, import #24: Pineda–Soto [PS98], logarytmy Bethego [JM05]); w wodorze od [721] przesunięcie Lamba jako import #25 (teoria poziomów H CODATA 2006 [MTN08], bez członu momentu anomalnego, który silnik już ma; $R_p$ z [A13]).

Stąd reszty: 1S–2S Ps $+11{,}7$ MHz (od [724]; $+15{,}6$ przed stałymi CODATA 2022; przed [720] $+1{,}74$ GHz — dokładnie brakujące $\alpha^5$ bez części HFS, $\alpha^6$ i $\alpha^7$ z [K04] [629]), $\nu_J$ $-1{,}5$ do $-4{,}9$ MHz (przed [720] $-0{,}27$ GHz), wodór $2P$ $+0{,}34$ MHz, Lamb wodoru $+0{,}46$ MHz (przed [721] $-1041$ MHz), 1S–2S wodoru $-3{,}94$ MHz (od [724]; $+3{,}94$ przed stałymi CODATA 2022; przed [721] $+7{,}13$ GHz — nie $+6{,}82$ GHz, jak podawał [429]: pomiar [P11] to środek ciężkości nadsubtelnej),
$3D_{5/2}-3S_{1/2}$ $-0{,}23$ MHz (przed [721] $+311$ MHz).

---

## 5. Czego klasyczna dynamika nie daje (wyniki negatywne)

Każda zasada była sprawdzana pod kątem tego, czy da się ją wyprowadzić z dynamiki. Poniżej
zestawienie prób rozstrzygających.

### 5.1. Warunek Bohra a faza zegara wewnętrznego

Model ma jedną fazę, której nie wprowadza żadna z zasad: fazę pętli momentu
magnetycznego. Pętla ma promień $R=\hbar/(mc)$, a ładunek obiega ją z prędkością $c$,
więc jej częstość spoczynkowa to $\Omega_0=c/R=mc^2/\hbar$, czyli częstość de Broglie'a.
Sprawdzamy, czy ten zegar wybiera całkowite $n$ [380, 603, 604].

**Faza czasu własnego.** Wzdłuż toru cząstki $i$ faza w laboratorium to
$\varphi_i(t)=(m_ic^2/\hbar)\int_0^t dt'/\gamma_i(t')$. W ciągu okresu $P$ zegar
orbitujący traci względem nieruchomego zegara o tej samej częstości

$$
\Delta\varphi_i=\frac{m_ic^2}{\hbar}\oint\Big(1-\frac{1}{\gamma_i}\Big)dt
=\frac{1}{\hbar}\oint T_i\,dt\;\big[1+O(v^2/c^2)\big],\qquad T_i=\tfrac12m_iv_i^2 .
\tag{5.1}
$$

**Krok 1: podział między cząstki.** W układzie środka masy
$\mathbf v_1=(m_2/M)\,\mathbf v$ i $\mathbf v_2=-(m_1/M)\,\mathbf v$, więc

$$
T_i=\frac{m_j}{M}\,T,\qquad T=\tfrac12\mu v^2,\qquad \sum_iT_i=T .
\tag{5.2}
$$

**Krok 2: działanie.** Energia kinetyczna jest jednorodna stopnia 2 w prędkościach,
więc $\mathbf p\cdot\mathbf v=2T$ przy dowolnym potencjale. Z definicji zmiennej
działania $\oint\mathbf p\cdot d\mathbf q=2\pi J$, stąd

$$
\oint T\,dt=\tfrac12\oint\mathbf p\cdot d\mathbf q=\pi J
\quad\Longrightarrow\quad
N_i\equiv\frac{\Delta\varphi_i}{2\pi}=\frac{m_j}{M}\,\frac{J}{2\hbar}.
\tag{5.3}
$$

Zegar liczy więc **główne działanie** $J=J_r+L$, a nie $L$. W rzędzie wiodącym nie zależy
od mimośrodu. W pozytonium $m_j/M=\tfrac12$ i $N_i=J/(4\hbar)$. W wodorze zegar
elektronu daje $N_e=0{,}49973\,J/\hbar$ ($=\tfrac12m_p/M$), a protonu $0{,}00027\,J/\hbar$.
Kwadratura na orbitach Keplera ($n=1$–$4$, $e\le0{,}95$) daje $0{,}250000$–$0{,}250005$ na
zegar w Ps [380, 603].

**Krok 3: następny rząd.** Z rozwinięcia $1-1/\gamma=\tfrac12\beta^2+\tfrac18\beta^4+\dots$
oraz średnich Keplera $\langle v^2\rangle=k/(\mu a_n)$,
$\langle v^4\rangle=(k/\mu a_n)^2\,(4/\sqrt{1-e^2}-3)$, przy $1/\sqrt{1-e^2}=J/L$:

$$
N_i=\frac{m_j}{M}\,\frac{J}{2\hbar}\,(1+\delta),\qquad
\delta=\frac{\langle v_i^4\rangle}{4c^2\langle v_i^2\rangle}=\frac{\alpha^2}{16n^2}\Big(\frac{4J}{L}-3\Big)\quad(\mathrm{Ps}).
\tag{5.4}
$$

Wzór (5.4) wyjaśnia zmierzone odchyłki od (5.3), sięgające $3\cdot10^{-5}$, z resztą
$\le5\cdot10^{-9}$, a po dodaniu wyrazu $\beta^6$ z resztą $\le2\cdot10^{-9}$ [380].
Czynnik $4J/L-3$ ma postać relatywistycznej poprawki kinetycznej Sommerfelda
$n/l-\tfrac34$, bo faza zegara jest działaniem swobodnej cząstki
$-mc^2\!\int d\tau/\hbar$.

**Krok 4: blokada fazy.** Warunek $N_i\in\mathbb Z$ daje $J=4N\hbar$ w pozytonium i
$J\simeq2N\hbar$ w wodorze, a nie $J=n\hbar$. Dla $n=1,2,3$ zegar Ps przesuwa się o
$\tfrac14,\tfrac12,\tfrac34$ cyklu. Dwa zegary pary nie dają dudnień: w układzie środka
masy $|\mathbf v_1|=|\mathbf v_2|$, więc $d(\varphi_1-\varphi_2)/dt=0$ dokładnie. Faza
opóźnienia $\Omega_0r/c$ między nimi nie ma struktury przy całkowitym $L/\hbar$ [380].

**Krok 5: co dokładnie brakuje.** Weźmy fazę lagranżjanu obu cząstek, liczoną względem
odniesienia o częstości poziomu $E/\hbar$. Z tożsamości Legendre'a $\mathcal L+H=\mathbf p\cdot\mathbf v$:

$$
\Phi=\frac1\hbar\oint(\mathcal L+E)\,dt=\frac1\hbar\oint\mathbf p\cdot\mathbf v\,dt=\frac{2\pi J}{\hbar},
\tag{5.5}
$$

co numerycznie zachodzi do $10^{-12}$ dla $n=1$–$3$ i $e\le0{,}9$ [603]. Odejmując (5.3)
zsumowane po cząstkach,

$$
\Phi-\sum_i\Delta\varphi_i=\frac1\hbar\oint T\,dt=\frac1\hbar\oint\big(E-V\big)\,dt .
\tag{5.6}
$$

Brakująca połowa jest więc dokładnie sprzężeniem fazy z potencjałem, $-q\phi/\hbar$
(faza cechowania), wraz z odniesieniem o częstości $E/\hbar$ zamiast $mc^2/\hbar$.
Dopiero wtedy jednoznaczność fazy, $\Phi=2\pi n$, daje $J=n\hbar$. Faza Maslowa $\tfrac12$
(zasada I) jest jeszcze osobnym efektem falowym. Jednoznaczna jest tylko suma po obu
cząstkach, a podział potencjału między nie jest nieokreślony. To zgadza się z mechaniką
kwantową, w której fala żyje we współrzędnej względnej.

Zegar nie jest przy tym fragmentem brakującej fali. Wzdłuż linii świata swobodnej
cząstki faza fali de Broglie'a $(\mathbf p\cdot\mathbf x-Et)/\hbar$ równa się dokładnie
$-mc^2\tau/\hbar$. Zegar jest więc tą samą falą, odczytaną wzdłuż toru. Brakuje pola
rozciągniętego w przestrzeni, o liczbie falowej $p/\hbar$, którego jednoznaczność wokół
orbity daje warunek Bohra.

**Krok 6: czy klasyczna pętla czuje potencjał?** Rozważmy elektron jako naładowaną pętlę
$R=\hbar/mc$ na orbicie wodoru [604]. Jednorodna część pola Coulomba znosi się z siłą
bezwładności, bo środek pętli spada swobodnie. Zostaje część pływowa:

$$
\Big\langle\frac{\delta\omega}{\omega}\Big\rangle\sim\frac{\alpha^4}{n^6\beta_{\rm wewn}^2}\;(+),
\qquad\text{wymagane}\qquad \frac{\langle V\rangle}{mc^2}=-\frac{\alpha^2}{n^2}
=-5{,}3\cdot10^{-5}\;(n=1).
$$

Zmierzone przesunięcie wynosi $10^{-11}$–$1{,}6\cdot10^{-7}$ na orbitę. Ma zły znak,
skaluje się jak $n^{-6}$ zamiast $n^{-2}$ i maleje z prędkością wewnętrzną.

**Wniosek.** Zegar wybiera właściwą zmienną: $J$, a nie $L$, niezależnie od $e$. Uzasadnia
to, że reguła działania (§2.5) odejmuje kwanty $J$. Wartości całkowitej i fazy Maslowa
zegar nie daje; zostają one treścią zasady I. Pole punktu zerowego (SED) też nie daje
stanu stacjonarnego $n=1$ [387].

Brak z kroku 5 można zapisać bez fali rozciągniętej w przestrzeni [627]. Suma po kolejnych
obiegach $\sum_N e^{iN\Phi}$ jest niezerowa tylko przy $\Phi=2\pi k$, więc jednoznaczność fali
to warunek interferencji fazy niesionej wzdłuż toru. Wynik zależy od sumowanej fazy. Zegar
pętli ($\Phi=(m_j/M)\pi J/\hbar$) daje $J=4N\hbar$. Faza (5.5) daje $J=k\hbar$, a ze skokiem
$-\pi/2$ w punktach zwrotnych — wartości reguły Q. Interferencja zastępuje więc jednoznaczność
fali, ale potencjał w fazie i odniesienie $E/\hbar$ zostają jednym importem: fazą $S/\hbar$.
Suma wybiera wartości, a nie prowadzi do nich orbity; w modelu to wystarcza, bo zasada I działa
jako reguła wyboru.

Odniesienie $E/\hbar$ ma przy tym sam zegar czasu własnego. Z wiriału dla $1/r$,
$\langle\sum_i\mathbf p_i\cdot\mathbf v_i\rangle=-\langle V\rangle$, wynika

$$
\sum_i\Big\langle\frac{m_ic^2}{\gamma_i}-m_ic^2\Big\rangle=E
$$

dokładnie i relatywistycznie, z udziałem cząstki $(m_j/M)E$ (do $7{,}6\cdot10^{-12}$ na orbitach
z $e\le0{,}9$) [712]. Brakuje więc tylko pamięci. Składowa pola o pierwotnej częstości, propagująca
swobodnie (także progowa Kleina–Gordona), ma pamięć $\sim k^{-3/2}$ na obieg i rezonanse przy $J=2nh$.
Składowa sprzężona z potencjałem partnera, napędzana tym zegarem, ma mody związane, które rosną
rezonansowo dokładnie przy orbitach o energii poziomów. Pasma boczne $E+j\hbar\Omega=E_m$ odtwarzają
przy tym zasadę korespondencji [712]. Jest to jednak naładowana fala materii, a nie część pola EM.
Dla Ps działa ona tylko we współrzędnej względnej, a Maslowa nie daje.

Człon Darwina stanów S pozostaje importem także po próbie wyprowadzenia go z geometrii modelu.
Ładunek rozmyty szybkim ruchem daje kontakt $\tfrac16\langle\delta^2\rangle\nabla^2V$, a Darwin
Diraca odpowiada $\langle\delta^2\rangle=\tfrac34\lambda_C^2$. Pętla momentu $R=(g/2)\lambda_C$ daje
$\tfrac43(g/2)^2$ tej wartości, czyli 2S$_{1/2}-$2P$_{1/2}=+7142{,}69$ MHz, promień $r^*=R/2$ daje
$-14\,584{,}93$ MHz, a profil Plummera przeniesiony na ładunek $+69\,051{,}84$ MHz, wobec zmierzonych
$1057{,}845(9)$ MHz [Lundeen, Pipkin 1981] [713]. Izotropowe drganie 3D o amplitudzie $\hbar/2mc$
na oś odtwarza Darwina, z resztą $-137{,}66$ MHz o znaku przeciwnym do Lamba. Na orbicie Langera
pierścień nie jest osiągany (peryapsis $/R=17$–186), kontakt znika, a człon tensorowy
$(R^2/4r^3)(3(\hat s\cdot\hat r)^2-1)$ zmienia 2P$_{3/2}-$2P$_{1/2}$ o $+2434{,}82$ MHz (22 %) [713].
Dla spinu ½ ten tensor znika tożsamościowo, więc Darwin wymaga drgania 3D, gęstości w zerze i
spinu kwantowego. W Ps nadmiar pętli jest równy w obu kanałach: $+1796{,}60$ MHz dla 2$^1S_0$ i 2$^3S_1$.
Struktura $n=2$ Ps zawiera wirtualną anihilację i kontakt $C_n=\alpha^4mc^2/(4n^3)$ od [427–431]. Bieżący silnik
daje $\nu_J=18\,230{,}08$, $12\,744{,}86$ i $8\,359{,}22$ MHz wobec zmierzonych $18\,501{,}02(61)$ [Gurung 2020],
$13\,012{,}42(1{,}67)$ [Hagena 1993] i $8\,627{,}94(95)$ MHz [Sheldon 2023]. Wspólna reszta $\approx-268$ MHz to blok
$m\alpha^5$ niezależny od spinu [640, 714]. Od [720] jest on importem #24 (zasada IV): równanie (3.8) Pinedy–Soto [PS98]
z logarytmami Bethego [JM05], dodane do energii poziomu Ps. Poziomy $n=2$ przesuwają się dokładnie o import ($2^3S_1$ $+263{,}13$, $2P$
$-2{,}91$ MHz). o-Ps: $\nu_J=18\,496{,}12$ / $13\,010{,}90$ / $8\,625{,}26$ MHz, reszty $-4{,}90$ / $-1{,}52$ / $-2{,}68$ MHz.
p-Ps: $2^3S_1-2^1P_1$ $+3{,}90$ MHz. 1S–2S: reszta $+15{,}62$ MHz. Linie $2p\to1s$ przesuwają się o $-8{,}219$ µeV; o-Ps
$J=2$ to 5,1017412 eV = 243,0233 nm, p-Ps 5,1025717 eV = 242,9838 nm. Czasy życia i fotony anihilacji się nie zmieniają,
a reszta wobec teorii ($-1{,}5$ do $-2{,}1$ MHz) to rząd $\alpha^6$.

Zegar drgania Diraca, o częstości $2(mc^2+E)/\hbar$, jako źródło pola swobodnego o progu $2mc^2$ ma największe
rezonanse pamięci dokładnie przy $J=nh$, bez sprzężenia pola z potencjałem [715]. Rachunek jest jednak tożsamy
z zegarem Comptona przy $\hbar\to\hbar/2$, co jest czynnikiem ½ z [603]. Kontrast rezonansów spada od 5,7 do 1,7
wraz ze wzrostem $L$, a $L$ nie jest wybierane. Opóźnienie zegara $2E$ dają tylko zegary obu cząstek razem.
Zegar samego elektronu przesuwa 1S–2S wodoru o $-2{,}71$ THz wobec pomiaru [Parthey 2011], a w Ps daje czynnik 4 [715].
Spin nie przejmuje roli pamięci. Kąt jego składowej w płaszczyźnie orbity, mierzony od peryapsis, zmienia się
na obieg o $(\pi\alpha^2/L^2)[(g-2)+3(g-1)S_\parallel/L]$, ponieważ człon spin–orbita przesuwa także apsydy. Silnik
odtwarza ten wzór dla wodoru do 3 % [716]. Jedyny zatrzask, $S_\parallel\approx0$, daje $|L+s|=1{,}803$, więc nie
wybiera $j$. W p-Ps klasyczny moment dipol–dipol tworzy spin całkowity, rosnący o $1{,}8\cdot10^{-5}$ na okres [716].
Relatywistycznie warunek rezonansu wspólnego zegara, $2|E|=j\hbar\Omega_r$, wyznacza
$N=J_r+\sqrt{L^2-\alpha^2\hbar^2}$, czyli energię $E=-\alpha^2/(2n^2)-\tfrac38\alpha^4/n^4$ niezależną od $L$ [717].
Struktura subtelna wodoru albo znika, albo, przy jawnych członach Darwina i spin–orbita, przesunięcie Lamba wychodzi
$+29\,198$ MHz, 27,6 raza więcej niż zmierzone. W Ps wszystkie przedziały $n=2$ odbiegają o $+14{,}3$ GHz. Reguła
EBK przy Langerze [628] pozostaje jedynym warunkiem zgodnym z rzędem $\alpha^4$.
Izotropowe drganie Diraca (amplituda $\hbar/2mc$ na oś, częstość $2mc^2/\hbar$) przyjmujemy więc jako fizyczną
treść dwóch importów — kontaktu Darwina [713] i reguły działania w rzędzie Bohra [715] — bez zmiany ich wartości
liczbowych, które w rzędzie $\alpha^4$ zostają przy EBK [717, 718].
Dlaczego zegar trafia w $J=nh$, choć nie jest sprzężony z potencjałem: w granicy nierelatywistycznej jego warunek to
$2\langle T\rangle=j\hbar\Omega_r$ — energetyczny warunek Bohra z 1913 r. Zegar zna potencjał przez wirial. W Keplerze
$\langle T\rangle=|E|$, a $E(J)$ jest jednorodne stopnia $-2$, więc $J\Omega=2|E|$ i warunek jest dokładnie $J=j\hbar$
(numerycznie do $10^{-13}$) [722]. Poza Keplerem ta równoważność znika: oscylator izotropowy dostaje $E=2j\hbar\omega$ bez
energii punktu zerowego $\tfrac32\hbar\omega$, a zaburzenie $\beta/r^2$ przesuwa poziomy $(1+L/\Lambda)\approx2$ razy mocniej niż QM [722].
Zegar ten już niesie fazę działania: $2T=\mathbf p\cdot\dot{\mathbf q}$, więc jego faza to $-S_0/\hbar$, a
$2\langle T\rangle=J_r\Omega_r+L\Omega_\phi$ [723]. Odczytany w czasie (źródło punktowe i pole) daje jeden warunek. Odczytany
w przestrzeni (ta sama faza w tym samym punkcie na kolejnych obiegach, skok $-\pi/2$ w punkcie zwrotnym) jest jednoznaczny
dokładnie w torusach EBK, także na orbitach niezamkniętych (Coulomb + $\beta/r^2$: ścisłe widmo 2D QM), a w rezonansach
odczytu czasowego dokładnie antysymetryczny. Przy skończonym czasie obserwacji filtr przepuszcza jednak wąskie pasy
przez punkty EBK, które znikają dopiero przy porównaniu kilku czasów [723]. Zasada I wymaga więc fali w przestrzeni
konfiguracyjnej i skoku Maslowa, a nie tylko zegara.
Fizyczny nośnik tej fali — pole ruchu względnego pary ze źródłem na cząstce o fazie cechowania $S_0-Et$ — daje Maslowa w swoich modach ($J_r=n_r+\tfrac12$, w 3D Langer), ale nie w fazie źródła: na własnym torusie EBK źródło i mod różnią się dokładnie o $\pi$ na okres radialny (2D), więc źródło rezonuje na krzywych jednego warunku, a orbita z siłą zwrotną nie zatrzaskuje się (0/8) [743]. Gdy źródło przejmuje fazę retardowanego pola pamięci, skok przechodzi do niego dynamicznie (poślizg $-3{,}103$ rad na okres radialny w torusie EBK, niezależnie od opóźnienia), ale źródło śledzi dominujący mod na każdej orbicie, więc torus nadal nie jest wybrany (0/8) [744]. Siła z gradientu natężenia pola pamięci (jak u kropli chodzących po fali) też nie zatrzaskuje orbity (0/12); pole wielomodowe wykonuje pracę [745]. Wyróżnia ona torus EBK (0,5; 1) jako najwolniejszy z 49 startów, ale nie jako atraktor i nie w drugim punkcie EBK, także przy sile przeskalowanej do tej samej względnej siły pola [746, 747]. Nośnik daje więc fazę Maslowa, a nie warunek na orbitę. Skok $-\pi/2$ jako warunek na orbitę zostaje importem.
Na orbicie osadzonej w 3D ten sam odczyt daje połówkę Langera. Współrzędna $\vartheta$ nachylonej płaszczyzny ma
dwa punkty zwrotne na obrót, więc skok Maslowa dodaje $-\pi$ na obrót, a jednoznaczność wymaga $J_r=(n_r+\tfrac12)\hbar$
i $L=(l+\tfrac12)\hbar$. Na Coulombie + $\beta/r^2$ to ścisłe widmo 3D QM: 18/18 punktów Langera spójnych przy
każdej długości przebiegu, 18/18 punktów 2D antysymetrycznych, 0/200 losowych torusów fałszywie spójnych [726].
Z precesją węzła (liniowy Zeeman orbitalny, $H=H_0+\omega L_z$) trajektoria obiega trzeci cykl torusa, który nie ma
kaustyki, więc ten sam odczyt daje $L_z=m\hbar$ całkowite: 16/16 torusów spójnych, $L_z=m+\tfrac12$ antysymetryczne,
0/100 losowych fałszywie spójnych; zarejestrowany test przeszedł dopiero po poprawce przekroju (orbity biegunowe) [727].
Cały warunek EBK 3D wynika więc z orbit, z jedynym importem: skokiem $-\pi/2$. Mechanizm działa dla wodoru; para e⁺e⁻
nie ma orbitalnego Zeemana (p-Ps), a w o-Ps węzeł precesuje wokół $\mathbf J$.
Tam sama faza orbitalna kwantowałaby $\mathbf L\cdot\hat{\mathbf J}$ — źle. Z fazą geometryczną spinu jako bąka warunek
jednoznaczności to $|\mathbf J|-|\mathbf S|\in\mathbb Z$, więc przy długości spinu reguły Q $|\mathbf S|=\tfrac32$ wychodzi dokładnie
trójkąt silnika $|\mathbf J|=J+\tfrac12$ (6/6 punktów 2³P_J spójnych, 0/100 losowych), a przy $|\mathbf S|=1$ — $|\mathbf J|$ całkowite [728].
Połówka $|\mathbf J|$ pochodzi z długości spinu $S+\tfrac12$. Ta z kolei wynika z warunku Diraca ($2|\mathbf S|$ całkowite,
inaczej faza geometryczna nie jest jednoznaczna) i skoku Maslowa na czapie sfery spinu: $S_z=|\mathbf S|-\tfrac12-n$, $2|\mathbf S|$ stanów,
przy liczbie stanów elektronu 2 [729]. Sprzężenie dwóch spinów Ps tym mechanizmem nie wychodzi: suma faz geometrycznych
wybiera $|\mathbf S|=1,2$ zamiast singletu $\tfrac12$ i trypletu $\tfrac32$; potrzebna jest parzystość trójkąta
$|\mathbf J_1|+|\mathbf J_2|+|\mathbf J|-\tfrac32\in\mathbb Z$ [LY95] [729]. Ta jednak też jest skokiem Maslowa: w reprezentacji Schwingera
(spin = para oscylatorów, zwykła przestrzeń konfiguracyjna) cykl precesji dwóch spinów ma indeks $\mu=6$, długość spinu
$\mu=4$, rzut $S_z$ $\mu=4$; EBK daje singlet $\tfrac12$ i tryplet $\tfrac32$, a dla spinów 10 + 10 widmo $\mathbf s_1\cdot\mathbf s_2$
ze stałym błędem $-A/8$ [730]. Cała reguła Q wynika więc z jednoznaczności fali i jednego skoku $-\pi/2$, dla spinów
liczonego w polaryzacji Schwingera.

Zastosowana do hamiltonianu silnika bez spinu (kinetyka relatywistyczna, Coulomb, człon Darwina;
pęd kanoniczny $\gamma m\mathbf v+\partial E_D/\partial\mathbf v$), ta interferencja daje strukturę subtelną
bez spinu dokładnie w rzędzie $\alpha^4$ [628]:

$$
\Delta E_{nl}=m\alpha^4c^2\Big[\frac{11}{64n^4}-\frac{1}{2n^3(2l+1)}\Big]\quad(\mathrm{Ps}),
$$

przy każdym $l$, także $l=0$, a dla wodoru $l\ge1$ z resztą ścisłego wzoru Sommerfelda. Reszty skalują
się jak $\alpha^6$. Reguła Q nie jest więc od dynamiki niezależna: przy jednej zaimportowanej fazie poziomy
wynikają z klasycznego hamiltonianu modelu.

Część spinowa wychodzi tak samo [701–708]. Na ścieżce mechanicznej, okres radialny po okresie,
liczymy działanie kanoniczne $J+\oint(L_{q\mu}+L_T)\,dt$ (§2.3) i energię zachowaną. Przesunięcie
poziomu wynosi $\Delta E=-(2Ry/n^3)(n_{\rm dz}-n_E)$, a spin–orbitę wyodrębnia różnica wodór − antywodór
przy tych samych spinach:

$$
\frac{\Delta E_{\rm H}-\Delta E_{\bar{\rm H}}}{\Delta E_{2P_{3/2}-2P_{1/2}}\cos(\hat{\mathbf L},\hat{\mathbf s})}
=0{,}8912\quad\text{wobec}\quad \tfrac89=0{,}8889 .
$$

Połowę Thomasa daje $L_T$, który odejmuje dokładnie połowę $L_{q\mu}$. Dla pozytonium różnica
o-Ps − p-Ps daje $0{,}958$–$1{,}019$ (przy 8192 krokach na orbitę $0{,}9993$–$0{,}9994$ [711]) wartości $\tfrac89(a\,\mathbf L\cdot\mathbf S+b\,S_{12})$ z multipletu
$2^3P_J$ [H93] po odjęciu klasycznej energii dipol–dipol p-Ps. Czynnik $8/9$ to stosunek klasycznego
$\langle r^{-3}\rangle$ na orbicie Langera do kwantowego. Jest to efekt kwantowy, w modelu nazwany regułą
Borna $9/8$ [699, 700].

Część spinowa struktury subtelnej jest więc w klasycznej elektrodynamice modelu. Brakuje tylko kwantowego
$\langle r^{-3}\rangle$. Energia z $U_{qd}$ daje natomiast $g/(g-1)\cdot\tfrac89=1{,}775$ [701, 704], bo przy
sumie chwilowej nie jest zachowana. Żadna energia fotonu modelu nie jest jednak z niej liczona [708]. Na sumie
opóźnionej, gdzie $U_{qd}$ należy do energii zachowanej, wartość $\tfrac89$ daje działanie $J+\oint L_T\,dt$
(0,8876) [709]. Relacja Hamiltona $dJ_r=T\,dE-\Delta\varphi\,dL$ na rodzinie orbit o stałym $L$ tego wyboru nie
rozstrzyga. Całki spinowe na okres zależą tam tylko od $L$, bo $\oint r^{-3}dt=2\pi m/(Lp)$, więc spełnia ją
każdy kandydat [709]. Rozstrzygnąć może dopiero $\partial J_r/\partial L|_E=-\Delta\varphi$, czyli precesja peryapsu.
Na rodzinie zmieniającej $L$, dla pozytonium bez pola zewnętrznego, para sumy chwilowej
ma część spinową reszty $3\cdot10^{-9}$, a pozostali kandydaci $5\cdot10^{-6}$ [711]. Ta para daje o − p
$=0{,}9993$ i $0{,}9994$ wartości $\tfrac89(a\,\mathbf L\cdot\mathbf S+b\,S_{12})-U_{dd}(p)$ [H93], na przykład $-1819{,}36$ MHz wobec
$-1820{,}57$ MHz [711]. Na sumie opóźnionej żaden z czterech kandydatów nie tworzy pary z energią z $U_{qd}$:
$J+\oint L_T\,dt$ daje w wodorze 0,8876, ale dla Ps 0,33 [711]. Para tej sumy pozostaje otwarta.

### 5.2. Pozostałe zasady

**Element macierzowy (II).**
- Żadna jedna zasada punktu środkowego nie daje temp E1 wszystkich stanów w 10 % [599, 600, 615]. Sprawdzone były cztery średnie orbity, każda z dwiema częstościami, średnia Kramersa wzdłuż drogi i iloczyn $c_ic_f$.
- Element macierzowy samej fali EBK (Langer, jednorodne Airy) daje $\tau(2p)=1{,}653$ ns wobec 1,600(4) ns zmierzonych i 1,596 ns QM; elementy radialne są 1,7–5,3 % za małe [732]. Ten błąd pochodził jednak ze zszycia gałęzi Airy'ego: fala EBK jednorodna przy obu punktach zwrotnych (odwzorowanie na oscylator) daje elementy 0,1–0,5 % od QM i $\tau(2p)=1{,}608$ ns, 2,1σ od pomiaru; czasy życia $np$ stale ~0,9 % nad QM [733]. Nadmiar silnika (5–6 %) jest więc własnością reguły B, nie semiklasyki [733].
- Człon porządku jest dokładny tylko w granicy $l\to\infty$ [595].
- Rozgałęzienie „wbrew” $\Delta l$ dla spinu 1 maleje jak $l^{-4}$, ale nie znika [611]. Dwa kroki przez stan pośredni (zmiana $L$, potem przestawienie sprzężenia ze spinem), każdy w punkcie środkowym reguły B, dają $p=1/(4l_>^4)$: asymptotykę dokładnie, ale nie wartość przy skończonym $l$ [625].

**Reguła Borna (III).**
- Klasyczny układ $2P$ Ps w polu jest chaotyczny przy 0,01–0,3 T: od 53 do 87 % trajektorii ma dodatni wykładnik Lapunowa [602]. Torusów EBK tam nie ma.
- Bilans energii fotonu wyznacza wagi tylko w blokach $M$ o co najwyżej dwóch stanach (1S) [605].
- Średnie czasowe w klasycznej dynamice stanów koherentnych mylą wagi o 0,10–0,23 [609].
- Ergodyczność stanów własnych nie odtwarza składu stanów nawet w słabym polu [607, 608].
- Reguła Q wystarcza tylko przy $B\lesssim0{,}003$ T (baseny $J$) i $B\gtrsim1$ T (rzuty iloczynowe) [606].

**Punkt $r=0$ (IV).** Mod pola orbity przy $\hbar\omega=mc^2$ ma amplitudę $\sim10^{-804}$
(harmoniczna 37 557 orbity 1s), więc anihilacja nie jest modem klasycznego pola [587].
Logarytm Bethego z widma orbity wychodzi $2{,}62/2{,}49$ wobec $2{,}984/2{,}812$ (1s/2s), z
niedoborem $\approx0{,}34$ niezależnym od $n$. Wersja z różnicami reguły B nie ma
kontinuum, które dominuje [621].

### 5.3. Prototyp pola lokalnego: co wynika z dynamiki

Obok silnika zbudowaliśmy prototyp, w którym orbita zapisuje swoją fazę w polu o skończonej pamięci, a pole prowadzi orbitę (zegar fazy $\oint\mathbf p\cdot d\mathbf x$) [871–990]. Klasyfikacja wyników [991]: *wyprowadzone* — bez współczynnika policzonego ze znanego wyniku; *warunkowe* — zależne od konstrukcji, której dynamika nie narzuca; *import* — wpisane, także w postaci fazy.

| wielkość | status | wynik |
|---|---|---|
| poziomy $n$ | przyciąganie wyprowadzone, cel $2\pi n$ importem | $J-n\le2{,}4\cdot10^{-5}$, $E=$ Bohr$(J)$ do $4{,}6\cdot10^{-6}$ [949, 954] |
| moment $L=l+\tfrac12$ | warunkowe (skok Maslowa w zegarze, start $J_r\ge\tfrac12$) | 11/12 startów w każdym kanale [953] |
| relatywistyka, precesja BMT | wyprowadzone | Sommerfeld do $0{,}2\%$, BMT do $6{,}6\cdot10^{-4}$ [945, 961] |
| $2P_{3/2}-2P_{1/2}$ wodoru | znak i rząd wyprowadzone, $\langle r^{-3}\rangle$ importem | $0{,}885/0{,}890$ pomiaru; z importem $10\,959{,}06$ MHz ($45{,}323$ µeV), $-9{,}1\cdot10^{-4}$ [956, 957] |
| Darwin, nadsubtelna, anihilacja | import (skok fazy ze współczynnikiem z wyniku) | 1S wodoru $1\,420{,}637$ MHz ($+1{,}6\cdot10^{-4}$), 1S Ps $203\,058{,}49$ MHz ($-1{,}6\cdot10^{-3}$) [946, 955, 962, 988] |
| przejście $2\to1$ | częstość i bilans wyprowadzone | $E_2-E_1$ do $10^{-5}$, bilans do $2\cdot10^{-5}$ [980, 985] |
| $\tau(2p)$ wodoru | warunkowe (konstrukcja śladu) | $0{,}94\times1{,}600$ ns; siedem konstrukcji $0{,}34$–$2{,}27\times$ [979, 984] |
| reguła $\Delta l$, kształt stanu | import | tylko z jawnej symetrii; przekrycie z modem $0{,}69/0{,}17/0{,}61$ (1s/2s/2p) [982, 990] |

Wszędzie poza częściami spinowymi wodór $F=0$ i $F=1$ oraz p-Ps i o-Ps dają te same liczby. Wynik jest negatywny w tym samym miejscu co w punkcie 5.1: dynamika pola przyciąga orbity do poziomów i wytwarza przejście z właściwą częstością, ale całkowitość, połówka Maslowa, współczynniki kontaktowe i kształt stanu muszą być wpisane. Prototyp nie zastępuje więc żadnego importu silnika [988, 991].

---

## 6. Granice dziedziny

1. **Bariera Comptona** $r^*$: poniżej niej punktowa elektrodynamika przestaje obowiązywać i przebieg się kończy. Momenty są porównywalne z polem Coulomba dopiero dla $r\lesssim r^*\approx2\cdot10^{-3}a$.
2. **Retardacja:** stosunek okresu do czasu przelotu światła musi być $\ge150$; to margines całkowania, a nie fizyka.
3. **Tempo E1 stanów $p$:** 66–95 % tempa $\Delta l=-1$ pochodzi z harmonicznych poza siatką ($s\ge n$). Całość zgadza się dzięki kompensacji, a kanały daje podział z punktu środkowego [612, 613]. Zostawał nadmiar 6 %, w tym 2p $+4{,}7\,\%$ ($\sim19\sigma$); od [734] tempo E1 bierze się z elementu macierzowego fali EBK (zasada I) — 2p $1{,}608$ ns ($+2{,}1\sigma$), stany $np$ ~1 % nad QM [733, 734]. Ta sama fala daje E2 (elementy $r^2$ 0,04–0,57 % od QM; klasyczne E2 silnika w 3d ~29 % za małe), a fala spinu — M1 obrotu pojedynczego spinu dokładnie; M1 między sprzężonymi stanami spinu (21 cm, ²⁰⁹Bi⁸²⁺) wymaga współczynników 6j [735]. Od [736] silnik liczy E2 z elementu $r^2$ tej fali (3d: udział 9,87·10⁻⁶ wobec QM 9,95·10⁻⁶; fałszywy kanał E2 ze stanów $p$ usunięty, $\tau(2p)$ $1{,}60826$ ns), a M1 przewrócenia spinu jako tempo przejścia tryplet → singlet z elementu fali spinu i wagi 6j (Ps 1³S₁ → 1¹S₀ $3{,}38\cdot10^{-8}$ s⁻¹, 21 cm z momentem protonu); regresja bez zmian [736]. Resztę ~1 % zamyka rząd $\hbar^2$ tej samej fali (człon Schwarza odwzorowania, bez parametru): elementy E1 do ~10⁻⁴ QM, $\tau(np)$ 0,02–0,03 % pod QM, 2p $1{,}5957$ ns ($-1{,}1\sigma$) — na razie offline [737]. Od [738] silnik liczy elementy E1 i E2 z tej fali: $\tau(2p)$ $1{,}5957$ ns ($-1{,}07\sigma$), Ps 2P $3{,}190$ ns; zmiana czasu emisji ujawniła, że basen spinów 1s po emisji zależy od fazy precesji (linia $2P_{1/2}$ jednej kaskady −4,6 µeV poza składowe $F$) [738]. Próg kąta spinów dla basenu $F$ stanu 1s daje energię składowej $F$, ale nie rozgałęzienie: kąt przy emisji wyznacza basen $(j,F)$ stanu 2p, więc $F'=0$ wychodzi 0 / 0,125 / 0 zamiast 6j 1/3 / 2/3 / 0 — reguła zostaje opcją [739]. Stany $s$ dryfowały przy $n\ge7$ o 18–25 % [560]. Poza oknem fali EBK ($|{\rm poziom}-n|\ge0{,}05$) zostaje reguła punktu środkowego z $\omega_m$; w zbadanych sondach i scenariuszach ta ścieżka nie decyduje o żadnym fotonie, a wymiana $\omega_m$ na częstość fotonu pogarsza czasy życia stanów s [742].
4. **Przesunięcie Lamba tylko jako import** (§4.3): Ps [720], wodór [721] (Lamb $+0{,}46$ MHz, 1S–2S $-3{,}94$ MHz od pomiaru, reszta = $\alpha(Z\alpha)^6$; stałe silnika CODATA 2022 od [724]). Logarytm Bethego z widma orbity daje skalę z dokładnością do 12 %, ale nie dokładną wartość [621].
5. **Pole pośrednie:** skład stanów własnych przy $\ge3$ stanach na blok $M$ (Ps $2P$, $\sim$0,01–0,3 T) jest importem III i nie redukuje się do klasyki [602, 605–609].
6. **Tryplet $T_0$ nie ma klasycznego odpowiednika:** antyrównoległe spiny to w modelu singlet. Prawo płaszczyzny $3\gamma$ dla dowolnej polaryzacji jest gotowe [588].
7. **Zakres wyboru Borna przy powstaniu:** wodór w polu i Ps $l\ge2$ w polu używają jeszcze basenów reguły Q [619].
8. **Bilans pędu w sumie retardowanej z momentami:** reszta $\sim\beta^2$ (2–6 % siły dipolowej przy $\beta=0{,}1$–$0{,}2$) wynika z różnicy między siłą na dipol punktowy a siłą na rozłożone źródła [571–573]. W produkcji to rząd $10^{-10}$ siły Coulomba, a estymator sekularny jej nie dziedziczy. To znana niespójność reprezentacji bez skutku obserwowalnego.
9. **Poza modelem:** funkcja falowa, zasada Pauliego, poprawki radiacyjne poza #11, rozpraszanie Bhabhy, ośrodek.

---

## 7. Wnioski

Relatywistyczna klasyczna elektrodynamika dwóch ciał z momentami magnetycznymi zachowuje
wartości kwantowe przez całą kaskadę i czas życia. Dotyczy to siatki długości $L$,
całkowitego $n$ i całkowitego $J$. Daje ona też wybór kanałów E1 przy emisji i cały
hamiltonian Breita–Pauliego rzędu $1/c^2$.

Czterech rzeczy nie daje: widma (I), elementów macierzowych przy skończonym $l$ (II),
reguły Borna w obszarach chaotycznych (III) i QED w punkcie kontaktu (IV). Te braki są
zmierzone, a nie założone. Przy czterech zasadach i wyłącznie zmierzonych stałych model
odtwarza pomiary pozytonium do $10^{-4}$, strukturę $2P$ wodoru w granicach niepewności,
a granice dziedziny są nazwane i mają oszacowaną skalę. Strukturę subtelną, bez spinu i ze spinem,
łącznie z połową Thomasa, daje klasyczny hamiltonian przy jednej zaimportowanej fazie $S/\hbar$. Zostaje
tylko kwantowy czynnik $\langle r^{-3}\rangle$ [628, 706].

---

## Literatura

- [AG94] A. H. Al-Ramadhan, D. W. Gidley, Phys. Rev. Lett. 72, 1632 (1994).
- [V03] R. S. Vallery, P. W. Zitzewitz, D. W. Gidley, Phys. Rev. Lett. 90, 203402 (2003).
- [I14] A. Ishida i in., Phys. Lett. B 734, 338 (2014).
- [F93] M. S. Fee i in., Phys. Rev. Lett. 70, 1397 (1993).
- [H93] R. Hagena i in., Phys. Rev. Lett. 71, 2887 (1993).
- [L94] R. Ley i in., Hyperfine Interact. 89, 327 (1994).
- [K04] S. G. Karshenboim, Int. J. Mod. Phys. A 19, 3879 (2004) (teoria Ps, tab. 4 i 5).
- [G20] L. Gurung i in., Phys. Rev. Lett. 125, 073002 (2020).
- [S23] R. E. Sheldon i in., Phys. Rev. Lett. 131, 043001 (2023).
- [PS98] A. Pineda, J. Soto, Phys. Rev. D 59, 016005 (1998); T. Fulton, P. C. Martin, Phys. Rev. 95, 811 (1954).
- [MTN08] P. J. Mohr, B. N. Taylor, D. B. Newell, Rev. Mod. Phys. 80, 633 (2008) (CODATA 2006, teoria poziomów wodoru).
- [A13] A. Antognini i in., Science 339, 417 (2013) (promień protonu z wodoru mionowego).
- [B19] N. Bezginov i in., Science 365, 1007 (2019).
- [P11] C. G. Parthey i in., Phys. Rev. Lett. 107, 203001 (2011).
- [LY95] R. G. Littlejohn, K.-L. Yu, J. Phys. Chem. 99, 2938 (1995) (semiklasyczne sprzężenie momentów pędu, parzystość trójkąta).
- [M-WB] M. Makowiecki, *Mechanika kwantowa*, rozdz. 33 „Wstęp do teorii promieniowania kwantów pola elektromagnetycznego”, pl.wikibooks.org (CC BY-SA, wersja 558852).
- [JM05] U. D. Jentschura, P. J. Mohr, Phys. Rev. A 72, 012110 (2005) (logarytmy Bethego $n\le200$).
- [Y10] T. Yamazaki, T. Namba, S. Asai, T. Kobayashi, Phys. Rev. Lett. 104, 083401 (2010).
- [HMW55] V. W. Hughes, S. Marder, C. S. Wu, Phys. Rev. 98, 1840 (1955).
- [BG66] W. S. Bickel, A. S. Goodman, Phys. Rev. 148, 1 (1966).
- [HP94] E. W. Hagley, F. M. Pipkin, Phys. Rev. Lett. 72, 1172 (1994); [LP81] S. R. Lundeen, F. M. Pipkin, Phys. Rev. Lett. 46, 232 (1981).
- [LJP75] S. R. Lundeen, P. E. Jessop, F. M. Pipkin, Phys. Rev. Lett. 34, 377 (1975).
- [H70] H. Hellwig i in., IEEE Trans. Instrum. Meas. IM-19, 200 (1970).
- [TR77] J. S. Tiedeman, H. G. Robinson, Phys. Rev. Lett. 39, 602 (1977).
- R. Karplus, A. Klein, Phys. Rev. 87, 848 (1952); W. E. Caswell, G. P. Lepage, J. Sapirstein, Phys. Rev. Lett. 38, 488 (1977); G. S. Adkins i in., Phys. Rev. A 68, 032512 (2003).
- P. Kustaanheimo, E. Stiefel, J. reine angew. Math. 218, 204 (1965) (regularyzacja KS).
- J. B. Keller, Ann. Phys. 4, 180 (1958); M. C. Gutzwiller, J. Math. Phys. 12, 343 (1971) (kwantowanie EBK, sumy po orbitach).
- G. W. F. Drake, R. A. Swainson, Phys. Rev. A 41, 1243 (1990) (logarytmy Bethego).
- C. Quigg, J. L. Rosner, Phys. Rep. 56, 167 (1979) (tożsamość kontaktu).
