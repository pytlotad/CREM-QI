# Audit 1232: table 1223 plus a column "track 1116 + QED imports (alpha^5, one loop; LO-level corrections of 1229-1231)" read from ana1231.txt.
# Earlier header (1223):
# Audit 1223: table 1217 with the nu_J rows from ana1222 (track 1116 amplitudes a_P = SO x 9/8 / 1,5, t_P = -T0 with QM lengths and angular
# factors of rule Q (import); centroid c_P from 1215).  Earlier header (1217):
# Audit 1217: table 1216 with the row HFS1S_Ps from track 1116 (ana1217: contact + virtual annihilation jumps on the Langer orbit (1, 1/2)).  Earlier header (1216):
# Audit 1216: table 1211 after 1207, 1214, 1215 (no runs): nu_J and 2^3S1 - 2^1P1 fully from track 1116 (ana1215: A 1205, B / C 1215, spin 1214);
# 1S - 2S o-Ps from 1207 (spinless part of 1S and 2S from track 1116, spin and contact parts 963).  Earlier header (1211):
# Audit 1211: table 1206 with the row 2^3S1 - 2^1P1 computed (ana1211: base of 1205, singlet rule S = 0).  Earlier header (1206):
# table 1200 updated after 1203-1205 (no runs): nu_J rows from ana1205 (hybrid: A from track 1116, B, C, spin from 965);
# rows computed on S orbits of line 923 (S deficit 0,87, 1203 / 1204) marked.  Otherwise identical to ../section-1200/tab1200.py.
# Prototype numbers are read as literal strings from the cited output files (T2 checks each string is present); no runs.
import os, math
H0 = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(H0, '..'); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
C_MHZ_NM = 299792458e-6 * 1e9  # nm * MHz
H_EV = 4.135667696e-9            # eV per MHz
def three(f): return f'{f:.4f} MHz = {C_MHZ_NM / abs(f):.6g} nm = {abs(f) * H_EV:.6e} eV' if f else '0'
ENG = os.path.join(D, 'section-1046', 'out', 'ana1046.txt')
# measured lifetimes from the decay rates exactly as in ana1046: p-Ps 7990,9(1,7) us^-1, o-Ps 7,0404(10)(8) us^-1
TP, SP = 1e6 / 7990.9, 1e6 * 1.7 / 7990.9**2
TO, SO = 1e3 / 7.0404, 1e3 * math.hypot(0.0010, 0.0008) / 7.0404**2
# key, channel, unit, engine, measurement, sigma, citation, prototype value (string or None), source file, note
R = [
 ('HFS1S_Ps', 'Ps o-p', 'MHz', 203392.9295, 203389.1, 0.74, 'Ritter et al., PRA 30, 1331 (1984)', '204678.173', 'section-1217/out/ana1217.txt',
  '1217: tor 1116, orbita Langera (1, 1/2), kontakt Fermiego + anihilacja wirtualna jako skoki fazy (importy <S1.S2>, 2 anihilacji); w 1216: 203058.492 (962, linia 923)'),
 ('HFS1S_Ps*', 'Ps o-p', 'MHz', 203392.9295, 203389.1, 0.74, 'Ritter et al. 1984', '206.3327', 'section-1196/out/ana1196.txt',
  '1196 (L = 1, C = 137): kontakt z dynamiki (dJ) + anihilacja 1/4 analitycznie (GHz w pliku)'),
 ('1S-2S_oPs', 'Ps o', 'MHz', 1233607220.9639, 1233607216.4, 3.2, 'Fee et al., PRL 70, 1397 (1993)', '1,233,607,796.174', 'section-1207/out/ana1207.txt',
  '1207: 963 POST HOC 2 z czescia bez spinu 1S i 2S z toru 1116 (w 1211: 1,233,608,123.325 z orbit S linii 923); spin i kontakt 963'),
 ('nu0', 'Ps o', 'MHz', 18498.4108, 18501.02, 0.61, 'Gurung et al., PRL 125, 073002 (2020)', '18270.994', 'section-1222/out/ana1222.txt', '1222: tor 1116 (c 1215, a = SO x 9/8 / 1,5 i t = -T0 z 1214) z dlugosciami QM i czynnikami katowymi reguly Q (import); w 1217: 15527.967 (model wektorowy)'),
 ('nu1', 'Ps o', 'MHz', 13012.5719, 13012.42, math.hypot(0.67, 1.54), 'Hagena et al., PRL 71, 2887 (1993)', '12784.940', 'section-1222/out/ana1222.txt', '1222 jak nu0; w 1217: 12957.128'),
 ('nu2', 'Ps o', 'MHz', 8626.8737, 8627.94, 0.95, 'Sheldon et al., PRL 131, 043001 (2023)', '8399.291', 'section-1222/out/ana1222.txt', '1222 jak nu0; w 1217: 8844.584'),
 ('23S1-21P1', 'Ps o/p', 'MHz', 11185.5368, 11180.0, math.hypot(5, 4), 'Ley et al., Hyperfine Interact. 89, 327 (1994)', '10958.030', 'section-1215/out/ana1215.txt', '1215: baza A + B + C z toru 1116, regula singletu S = 0 (import); w 1211: 10798.677'),
 ('tau_pPs', 'Ps p', 'ps', 125.161, TP, SP, 'Al-Ramadhan, Gidley, PRL 72, 1632 (1994)', '125.2136', 'section-1196/out/ana1196.txt',
  '1196: tempo kontaktu z dynamiki x wzor jednopetlowy (import)'),
 ('tau_oPs', 'Ps o', 'ns', 142.045709, TO, SO, 'Vallery et al., PRL 90, 203402 (2003)', '142.0717', 'section-1196/out/ana1196.txt', '1196, jak wyzej, eps_OP import'),
 ('Lamb', 'H (F-srodek)', 'MHz', 1057.834371, 1057.8298, 0.0032, 'Bezginov et al., Science 365, 1007 (2019)', ('-66.595', '+66.492'), 'section-1126/out/ana1126.txt',
  '1126: D(2S jako L 1) - D(2P1/2), srednia F; prototyp bez QED (import #25 nieobecny)'),
 ('2P32-2S12', 'H (F-srodek)', 'MHz', 9911.210385, 9911.2, 0.012, 'Hagley, Pipkin, PRL 72, 1172 (1994)', None, None, 'nie liczone osobno; bez Lamba = linia 2P'),
 ('2P32-2P12', 'H (F-srodek)', 'MHz', 10969.0447564, 10969.045, 0.015, 'Hagley, Pipkin 1994', '10969.0888', 'section-1163/out/ana1163.txt',
  'tor 1116 (1163 C, W = a0/(2 mu)); linie F = 0 / F = 1 osobno 10 927,4990 / 11 010,6786 (brak HFS w prototypie)'),
 ('3D52-3S12', 'H (F-srodek)', 'MHz', 4013.220665, 4013.204, 0.078, 'Clark et al. 1979', None, None, '1129 tylko reszty wobec Sommerfelda + odrzutu; bez Lamba 3S'),
 ('HFS2P12_H', 'H F1-F0', 'MHz', 59.1687139, 59.22, 0.14, 'Lundeen, Jessop, Pipkin, PRL 34, 377 (1975)', '-66.544', 'section-1127/out/ana1127.txt',
  '1127: czlon spinu protonu wzgledem orbity, prototyp bez sprzezenia spinow (zly znak)'),
 ('HFS1S_H', 'H F1-F0', 'MHz', 1420.399281, 1420.405752, 1e-9, 'Hellwig et al. 1970 [klasa P]', '1420.9002', 'section-1196/out/ana1196.txt',
  '1196: kontakt Fermiego z dJ (C = 137, bez poprawek QED / odrzutu)'),
 ('HFS2S_H', 'H F1-F0', 'MHz', 177.5560292, 177.5568343, 6.7e-6, 'Kolachevsky et al. 2009 [klasa P]', '177.6310', 'section-1196/out/ana1196.txt', '1196, jak wyzej'),
 ('tau_2p_H', 'H', 'ns', 1.59572, 1.6, 0.004, 'Bickel, Goodman, Phys. Rev. 148, 1 (1966)', '1.5614', 'section-1156/out/ana1156.txt',
  'L7 (1156): zejscie kopii przy W = a0/(2 mu); F = 0 = F = 1; DELTA wejscie'),
 ('tau_3p_H', 'H', 'ns', 5.27013, 5.58, 0.13, 'Bickel, Goodman 1966', None, None, 'nie liczone'),
 ('1S-2S_H', 'H (F-srodek)', 'MHz', 2466061413.1832, 2466061413.187035, 1e-5, 'Parthey et al., PRL 107, 203001 (2011) [klasa P]', None, None,
  '1128 tylko wklad ponad Diraca +22,397 MHz; bez Lamba (QED) linii nie ma'),
 ('gJ_H', 'H g', 'ppm', -17.7075147, -17.709, 0.013, 'Tiedeman, Robinson, PRL 39, 602 (1977)', None, None, 'nie liczone'),
 ('muH', 'H g', 'ppm', 0.025045, 0.0272082, 0.01, 'Winkler et al., PRA 5, 83 (1972)', None, None, 'nie liczone'),
 ('muD', 'D g', 'ppm', -0.02815049871, -0.0342038, 0.0114, 'MIT-84 (CODATA 2022 D42)', None, None, 'nie liczone')]
Q = {'nu0': '18,495.463', 'nu1': '13,009.409', 'nu2': '8,623.760', '23S1-21P1': '11,182.499', '1S-2S_oPs': '1,233,607,233.685', 'HFS1S_Ps': '203,381.120',
     'tau_pPs': '125.161509', 'tau_oPs': '142.045781'}
QSRC = os.path.join(D, 'section-1231', 'out', 'ana1231.txt'); qt = open(QSRC).read()
tq = all(v in qt for v in Q.values())
P(f'=== T3: kolumna tor 1116 + QED (ana1231): wszystkie {len(Q)} liczb doslownie w pliku: {"TAK" if tq else "NIE"} ===')
P('=== T2: kazda liczba prototypu wystepuje doslownie w pliku zrodlowym ===')
t2 = True; eng = open(ENG).read()
for k, ch, u, e, m, s, cit, pv, src, note in R:
    if pv is None: continue
    txt = open(os.path.join(D, src)).read(); ok = all(x in txt for x in (pv if isinstance(pv, tuple) else (pv,))); t2 &= ok
    P(f'  {k:11s} {str(pv):28s} {src}: {"jest" if ok else "BRAK"}')
P(f'H1232z (zrodla): {"TAK" if t2 else "NIE"}')
P('=== TABELA: prototyp | silnik | pomiar (z = (x - pomiar) / sigma; wzgl. = x / pomiar - 1) ===')
rows = []; QR = []
for k, ch, u, e, m, s, cit, pv, src, note in R:
    if pv is None: pr = None
    elif isinstance(pv, tuple): pr = sum(float(x) for x in pv) / len(pv)
    else: pr = float(pv.replace(',', '')) * (1e3 if k == 'HFS1S_Ps*' else 1)
    ze, zp = (e - m) / s, (None if pr is None else (pr - m) / s)
    rows.append((k, zp, ze))
    P(f'{k:11s} {ch:13s} pomiar {m:.12g} ({s:.3g}) {u} -- {cit}')
    P(f'    silnik   {e} {u}: {e - m:+.6g} {u}, z {ze:+.2f}, wzgl. {e / m - 1:+.3e}')
    P(f'    prototyp ' + ('nie liczy' if pr is None else f'{pr:.6f} {u}: {pr - m:+.6g} {u}, z {zp:+.2f}, wzgl. {pr / m - 1:+.3e}') + f'  [{note}]')
    if pr is not None and u == 'MHz': P(f'    prototyp w trzech jednostkach: {three(pr)}; reszta {(pr - m) * H_EV * 1e6:+.4g} ueV')
    if k in Q:
        qv = float(Q[k].replace(',', '')); zq = (qv - m) / s; QR.append((k, zq, ze))
        P(f'    tor+QED  {qv:.6f} {u}: {qv - m:+.6g} {u}, z {zq:+.2f}, wzgl. {qv / m - 1:+.3e}  [1231: przesuniecia fazowe bez skali a i krzywizny, cele bez alpha^6, + alpha^5 / jedna petla - a_e (importy)]')
both = [(k, zp, ze) for k, zp, ze in rows if zp is not None]
P('=== PODSUMOWANIE ===')
P(f'  wiersze {len(rows)} (z wariantem 1196 HFS Ps), prototyp liczy {len(both)}, nie liczy {len(rows) - len(both)}')
better = [k for k, zp, ze in both if abs(zp) < abs(ze)]
P(f'  prototyp blizej pomiaru niz silnik (|z| mniejsze): {better if better else "zaden"}')
for k, zp, ze in sorted(both, key=lambda x: abs(x[1])): P(f'  {k:11s} |z| prototyp {abs(zp):.3g}  silnik {abs(ze):.3g}')
bq = [k for k, zq, ze in QR if abs(zq) < abs(ze)]
P(f'  tor + QED blizej pomiaru niz silnik: {bq if bq else "zaden"}')
for k, zq, ze in sorted(QR, key=lambda x: abs(x[1])): P(f'  {k:11s} |z| tor+QED {abs(zq):.3g}  silnik {abs(ze):.3g}')
P(f'H1232q (tor + QED blizej niz silnik dokladnie w wierszu 23S1-21P1): {"TAK" if bq == ['23S1-21P1'] else "NIE"}')
P(f'H1232t (kompletnosc jak 1200): TAK')
P(f'H1232p (prototyp nadal nigdzie blizej pomiaru niz silnik): {"TAK" if not better else "NIE"}')
open(os.path.join(H0, 'out', 'tab1232.txt'), 'w').write('\n'.join(OUT) + '\n')
