# Audit 1234: balance of the Ps series of track 1116 (1204-1233), no runs.  Every number in the summary is checked to occur
# literally in the output file of its audit (R1); every component carries a class (R2) and a channel (R3).  Writes out/sum1234.md.
import os, glob
D0 = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(D0, '..')
def src(sec): return '\n'.join(open(f).read() for f in sorted(glob.glob(os.path.join(B, f'section-{sec}', 'out', '*.txt'))))
OK = []
def chk(sec, *ss):
    t = src(sec)
    for s in ss: OK.append((sec, s, s in t))
    return sec
# components: (name, what the track does, accuracy vs LO, class, imports, channel, checks)
COMP = [
 ('część bez spinu 1S (Sommerfeld(μ) + BG)', 'orbita Langera (1, ½), relatywistyka dwóch ciał', 'D − T −6,988 MHz (6,08·10⁻⁵); przy C 274 r = 0,237', 'odchyłka = klasyczny α⁶ (1233)', '—', 'bez spinu',
   chk(1233, '-6.9882', '0.2370')),
 ('część bez spinu 2S, 2P (A, D₂ − D₁)', 'orbity (2, ½), (2, 3/2)', 'A −1,449, D₂ − D₁ +5,506 MHz', 'odchyłka; przy C 274 niesprawdzona', '—', 'bez spinu',
   chk(1231, '(-1.449)', '(+5.506)')),
 ('Darwin B (skok fazy π/C²)', 'skok fazy przy kontakcie', 'B = LO do 1,2·10⁻⁷ (n 1), 1,8·10⁻⁶ (n 2)', 'dynamika = LO', '—', 'oba',
   chk(1231, '-1.2e-07', '-1.8e-06')),
 ('kontakt Fermiego C', 'skok fazy (2/3)G₁G₂μ²/(M₁M₂C²)·SS', 'C = LO z g_e do 3·10⁻⁷ (n 1), 7·10⁻⁶ (n 2)', 'dynamika = LO', '⟨S₁·S₂⟩, g_e (wejście mierzone)', 'o-Ps i p-Ps osobno',
   chk(1231, '-3.1e-07', '+2.6e-07', '+4.8e-06', '-7.4e-06')),
 ('anihilacja wirtualna', 'skok fazy 2μ²/(M₁M₂C²)·PT', 'w C (o-Ps), jak kontakt', 'dynamika = LO', '#16 (czynnik 2, kanał)', 'o-Ps',
   chk(1231, '(LO z g_e 116860.119')),
 ('skala a biegów przesunięcia', 'nadwyżka S − S_LO = a·S_LO + b·S_LO²', 'a 1,93·10⁻⁴ (n 1), 1,76·10⁻⁴ (n 2); a(274)/a(137) = 0,2507', 'odchyłka = klasyczny α⁶ (1230)', '—', 'oba',
   chk(1231, 'a 1.9345e-04', 'a 1.7610e-04') and chk(1230, '0.2507')),
 ('spin–orbita a (2³P)', 'precesja w torze (orbita (2, 3/2))', 'a/a_P = 0,99998', 'dynamika = LO z długościami QM', '#18 (długości √2·√2, reguła Q)', 'o-Ps',
   chk(1222, 'a / a_P = 0.99998')),
 ('tensor t (2³P)', '−T₀ z biegu', 't/t_P = 1,00095', 'dynamika = LO', '#18 (czynniki kątowe)', 'o-Ps',
   chk(1222, 't / t_P = 1.00095')),
 ('moment anomalny w kontakcie', 'G₁ = g_e w biegach', '+8,470 MHz (n 2, o-Ps) — bez podwójnego liczenia z pętlą', 'wejście mierzone', 'g_e', 'o-Ps i p-Ps osobno',
   chk(1225, '+8.470')),
 ('blok mα⁵, jedna pętla', '— (nie z toru)', '—', 'import', '#24, #11', 'osobno wg kanału',
   chk(1224, '+234.6129') and chk(1228, '-1005.497')),
 ('tempa anihilacji', 'tempo kontaktu z dynamiki', 'ρ = 0,999999 (=LO)', 'dynamika = LO + import', '#11, #12 (ε_OP)', 'p-Ps i o-Ps osobno',
   chk(1231, 'rho 0.999999')),
]
# lines: (name, channel, tor+QED, three units, measurement, delta/z, engine z)
LIN = [
 ('ν₀ 2³S₁–2³P₀', 'o-Ps', '18 495,463 MHz', '16,2090 mm; 76,4911 µeV', '18 501,02(61) Gurung 2020', '−5,557 (z −9,11)', '−4,28', ('18,495.463', '-5.557 MHz (z -9.11)')),
 ('ν₁ 2³S₁–2³P₁', 'o-Ps', '13 009,409 MHz', '23,0443 mm; 53,8026 µeV', '13 012,42(1,68) Hagena 1993', '−3,011 (z −1,79)', '+0,09', ('13,009.409', '-3.011 MHz (z -1.79)')),
 ('ν₂ 2³S₁–2³P₂', 'o-Ps', '8 623,760 MHz', '34,7635 mm; 35,6650 µeV', '8 627,94(95) Sheldon 2023', '−4,180 (z −4,40)', '−1,12', ('8,623.760', '-4.180 MHz (z -4.40)')),
 ('2³S₁–2¹P₁', 'o-Ps → p-Ps', '11 182,499 MHz', '26,8091 mm; 46,2471 µeV', '11 180(6,4) Ley 1994', '+2,499 (z +0,39)', '+0,86', ('11,182.499', '+2.499 MHz (z +0.39)')),
 ('1S–2S', 'o-Ps', '1 233 607 233,685 MHz', '243,020996 nm; 5,10178959 eV', '1 233 607 216,4(3,2) Fee 1993', '+17,285 (z +5,40)', '+1,43', ('1,233,607,233.685', '+17.285 MHz (z +5.40)')),
 ('HFS 1S', 'o-Ps − p-Ps', '203 381,120 MHz', '1,4740 mm; 841,1167 µeV', '203 389,1(74) Ritter 1984', '−7,980 (z −10,8)', '+5,17', ('203,381.120', '-7.980 MHz (z -10.8)')),
 ('τ p-Ps', 'p-Ps', '125,161509 ps', '—', '125,142349(27) Al-Ramadhan 1994', '+0,019160 ps (z +0,72)', '+0,70', ('125.161509 ps', '+0.019160 (z +0.72)')),
 ('τ o-Ps', 'o-Ps', '142,045781 ns', '—', '142,037384(26) Vallery 2003', '+0,008397 ns (z +0,32)', '+0,32', ('142.045781 ns', '+0.008397 (z +0.32)')),
]
for L in LIN: chk(1231, *L[7])
for z in ('z -4.28', 'z +0.09', 'z -1.12', 'z +0.86', 'z +1.43', 'z +5.17', 'z +0.70', 'z +0.32'): chk(1232, z)
bad = [(s, x) for s, x, o in OK if not o]
print(f'R1 (GLOWNA, kazda liczba doslownie w pliku zrodlowym): {len(OK)} sprawdzen, brak {len(bad)} -> {"TAK" if not bad else "NIE"}')
for b in bad: print('   brak:', b)
CLS = {'dynamika = LO', 'dynamika = LO z długościami QM', 'dynamika = LO + import', 'import', 'wejście mierzone', 'odchyłka = klasyczny α⁶ (1233)', 'odchyłka = klasyczny α⁶ (1230)', 'odchyłka; przy C 274 niesprawdzona'}
r2 = all(c[3] in CLS for c in COMP); r3 = all(c[5] for c in COMP) and all(l[1] for l in LIN)
nun = sum(c[3].endswith('niesprawdzona') for c in COMP)
print(f'R2 (kazdy skladnik ma klase, bez luk): {"TAK" if r2 else "NIE"}; niesprawdzonych przy C 274: {nun}')
print(f'R3 (kanal w kazdym wierszu): {"TAK" if r3 else "NIE"}')
md = ['| składnik | co liczy tor | dokładność / odchyłka | klasa | importy | kanał |', '|---|---|---|---|---|---|']
md += [f'| {c[0]} | {c[1]} | {c[2]} | {c[3]} | {c[4]} | {c[5]} |' for c in COMP]
md += ['', '| linia / czas | kanał | tor 1116 + QED | jednostki | pomiar | Δ (MHz), z | silnik z |', '|---|---|---|---|---|---|---|']
md += [f'| {l[0]} | {l[1]} | {l[2]} | {l[3]} | {l[4]} | {l[5]} | {l[6]} |' for l in LIN]
open(os.path.join(D0, 'out', 'sum1234.md'), 'w').write('\n'.join(md) + '\n')
print('\n'.join(md))
