# Audit 1284: Zeeman effect in the balance -- every number of the summary row found in its source output file -> out/chk1284.txt
import os
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..'); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
src = [('W1', 'section-727/out/ana727.txt', 'H727a (S to 1e-7, caustics equal): True'),
       ('W1', 'section-727/out/ana727.txt', 'n_r 0 l 1 m +1: m 1.0000/1.0000'),
       ('W2', 'section-1041/out/p1041_new.txt', 'F 1  srednia po n: g_J/g_s - 1 = -17.7067 e-6'),
       ('W2', 'section-1042/out/p1042_langer_64000_new.txt', 'F 0  srednia po n: g_J/g_s - 1 = -17.7075 e-6'),
       ('W3', 'section-1044/out/p1044_langer_64000_new.txt', '(1+de)/(1+dp) - 1 = +0.02519 e-6'),
       ('W3', 'section-1044/out/p1044_langer_64000_new.txt', '(1+de)/(1+dp) - 1 = +0.02485 e-6'),
       ('W4', 'section-1045/out/p1045_D.txt', '(1+de)/(1+dp) - 1 = +0.02830 e-6'),
       ('W4', 'section-1045/out/p1045_D.txt', '(1+de)/(1+dp) - 1 = +0.02805 e-6'),
       ('I1', 'section-651/out/ana651_v1.txt', "line(m=+-1 - T0') = +0.1597 ueV; measured-based 0.1597 ueV, ratio 0.99985"),
       ('I1', 'section-651/out/ana651_v2.txt', "T0' - m=+-1 = 11.8115 ueV, Breit-Rabi 11.8132, ratio 0.99985"),
       ('I1', 'section-651/out/ana651_v2.txt', "T0' - m=+-1 = 15.6785 ueV, Breit-Rabi 15.6807, ratio 0.99986"),
       ('I2', 'section-539/p539.txt', 'B 10.0 T x 2.7558: P_S 3.29446e-01 | (A) stationary: classical 3.0354, rule 1.0000 x P_S'),
       ('I3', 'section-677/out/hfs677.txt', '(E_b+E_d)-(E_a+E_c) = 1420.4855 MHz  (5.874656 ueV)  - ALPHA 1420.4(5): +0.0855 MHz = +0.2 sigma'),
       ('I3', 'section-677/out/hfs677.txt', 'ALPHA 1420.4(5): +708.6272 MHz = +1417.3 sigma')]
ok = 0
for k, f, t in src:
    g = t in open(os.path.join(A, f)).read(); ok += g; P(f'  {k} {f}: {"T" if g else "N"}  "{t}"')
P(f'R1: {ok}/{len(src)} podciagow obecnych -> {"TAK" if ok == len(src) else "NIE"}')
h = 4.135667696e-15; c = 299792458.0   # eV s, m/s
for B, e in ((0.1, 0.1597), (0.866, 11.8115), (1.0, 15.6785)):
    f = e * 1e-6 / h; P(f'  I1 Ps T0\' - (m = +-1) przy {B} T: {e} ueV = {f/1e6:.1f} MHz = {c/f*1e3:.2f} mm')
P('R2: przeglad reczny (wiersz w prereg1284.txt) -- W1-W4 liniowe w B z mechaniki, I1-I4 mieszanie stanow / foton -- importem')
P('R3: liczby nowe 0 (przeliczenia jednostek I1 nie sa nowymi liczbami)')
open(os.path.join(D, 'out', 'chk1284.txt'), 'w').write('\n'.join(OUT) + '\n')
