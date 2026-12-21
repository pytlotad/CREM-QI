# Audit 1218: review -- what would have to follow for the spin length 1/2 to stop being an import, and why spin and Maslov / Langer agree.
# Exact checks (fractions), no runs: (a) Langer identity for orbit and spin, (b) <S1.S2> from Maslov lengths |s| = s + 1/2 (729-730):
# splitting = QM, common offset -1/8; (c) Keppeler counting n = J_r + L and k = L + sigma with numbers of 1064.
import os, re
from fractions import Fraction as F
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t)
h = F(1, 2)
P('(a) l(l + 1) + 1/4 = (l + 1/2)^2 dla orbity i s(s + 1) + 1/4 = (s + 1/2)^2 dla spinu (ta sama tozsamosc, ta sama kaustyka):')
ok_a = all(F(l) * (l + 1) + F(1, 4) == (l + h) ** 2 for l in range(0, 8)) and all(s * (s + 1) + F(1, 4) == (s + h) ** 2 for s in (h, F(1), F(3, 2)))
P(f"H1218a: {'TAK' if ok_a else 'NIE'} (l = 0..7, s = 1/2, 1, 3/2)")
P('(b) <S1.S2> dla dwoch spinow 1/2: QM z s(s + 1), EBK z dlugosci Maslowa |s| = s + 1/2 (729), |S| = S + 1/2 (730):')
qm = {S: (S * (S + 1) - 2 * h * (h + 1)) / 2 for S in (F(0), F(1))}; eb = {S: ((S + h) ** 2 - 2 * (h + h) ** 2) / 2 for S in (F(0), F(1))}
for S in (F(0), F(1)): P(f'  S = {S}: QM {qm[S]}, EBK {eb[S]}, roznica {eb[S] - qm[S]}')
ok_b = (qm[1] - qm[0] == eb[1] - eb[0] == 1) and (eb[1] - qm[1] == eb[0] - qm[0] == F(-1, 8))
P(f"H1218b: {'TAK' if ok_b else 'NIE'} (rozszczepienie tryplet - singlet = 1 w obu; wspolne przesuniecie EBK -1/8, jak -A/8 w 730)")
for lab, A in (('H 1S (A = 1420,405752 MHz, Hellwig 1970)', 1420.405752), ('Ps 1S kontakt (4/7 x 203 389,1 MHz, Ritter 1984)', 4 / 7 * 203389.1)):
    c = -A / 8; P(f'  skutek przesuniecia -A/8 dla srodka obu kanalow, {lab}: {c:+.3f} MHz = {c * 4.135667696e-3:+.4f} ueV (rozszczepienie bez zmian)')
P('(c) liczenie polowek: n = J_r + L = (n_r + 1/2) + (l + 1/2) = n_r + l + 1; Dirac: k = L + sigma = j + 1/2, J_r\' = J_r - sigma (1057):')
ok_c = True
for n in range(1, 5):
    for l in range(n):
        Jr, L = F(n - l - 1) + h, F(l) + h; ok_c &= (Jr + L == n)
        for sg in ((h, -h) if l else (h,)):
            k, Jr2 = L + sg, Jr - sg; ok_c &= (k + Jr2 == n) and k == (l + sg) + h and k.denominator == 1 and Jr2.denominator == 1
P(f"H1218c: {'TAK' if ok_c else 'NIE'} (n <= 4: J_r + L = n; przy k = L + sigma oba dzialania calkowite -- polowka Maslowa i polowka spinu znosza sie, Keppeler 2002)")
t = open(os.path.join(D, '..', 'section-1064', 'out', 'ana1064.txt')).read()
re_ = [float(x) for x in re.findall(r'rho_e ([0-9.]+)', t)]; rp = [float(x) for x in re.findall(r'positron [0-9.e-]+ \(rho ([0-9.]+)\)', t)]
P(f'  1064: obrot spinu elektronu wodoru na okres radialny / precesja peryhelium rho_e = {", ".join(f"{x:.6f}" for x in re_)} (spin obraca sie z rozeta -> +-pi = +-1/2 dzialania); Ps rho = {rp[0]:.6f} (ani 1, ani 0 -> brak przesuniecia; 1140: suma m_s 2 pi = 0 mod 2 pi)')
P('kanaly: (a), (c) bez spinu kanalowego; (b) H F = 1 / F = 0 i o-Ps / p-Ps -- rozszczepienie jak QM, oba kanaly przesuniete o to samo -A/8')
open(os.path.join(D, 'out', 'ana1218.txt'), 'w').write('\n'.join(OUT) + '\n')
