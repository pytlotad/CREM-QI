import os
D = os.path.dirname(os.path.abspath(__file__))
src = os.path.join(D, '..', 'section-1161', 'out', 'p1161_Mu.txt')
M = {}
for l in open(src):
    t = l.split()
    for i in range(0, len(t) - 1, 2):
        try: M[t[i]] = float(t[i + 1])
        except ValueError: pass
CM = 29979.2458   # c in cm*MHz
UEV = 4.135667696e-3
L = []
def P(s): L.append(s); print(s)
e = M['F_2P3/2'] - M['F_2S']; m, s = 9871.0, 7.0; z = (e - m) / s
P(f"zrodlo: section-1161/out/p1161_Mu.txt (sonda p1160, drzewo 1161, para antimuon,electron)")
P(f"2S1/2-2P3/2 (srodek F): silnik {e:.6f} MHz = {CM / e:.6f} cm = {e * UEV:.6f} ueV")
P(f"  pomiar {m}({s}) MHz [Blumer i in., Mu-MASS, arXiv 2509.04674 (2025)]; reszta {e - m:+.4f} MHz = {(e - m) * UEV:+.4e} ueV; z {z:+.3f}")
P(f"  silnik - teoria QED 9874,367: {e - 9874.367:+.4f} MHz")
lamb = M['F_2S'] - M['F_2P1/2']; fs = M['F_2P3/2'] - M['F_2P1/2']
P(f"  rozklad: struktura subtelna 2P3/2-2P1/2 {fs:.6f} MHz (silnik; import #25 zmienia ja o -0,011 MHz wobec 1160: 10922,0986) - Lamb {lamb:.6f} MHz (import #25)")
P(f"  raport: 2P3/2-2P1/2 wobec pochodnej 10918,2(7,4) (nie niezalezna): {fs - 10918.2:+.4f} MHz, z {(fs - 10918.2) / 7.4:+.3f}")
P(f"  kanaly 2S (2P bez nadsubtelnej w sondzie): U_2S_F1 {M['U_2S_F1']:+.6f} MHz, U_2S_F0 {M['U_2S_F0']:+.6f} MHz")
P(f"H1162m: {'TAK' if abs(z) <= 2 else 'NIE'} (|z| {abs(z):.3f})")
open(os.path.join(D, 'out', 'ana1162.txt'), 'w').write('\n'.join(L) + '\n')
