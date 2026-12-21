# Audit 1228: Ps 1S hyperfine of track 1116 (1217) + one-loop alpha^5 (Karplus-Klein 1952: -(alpha/pi)(8/9 + ln2/2) m alpha^4 = 640 spinS(1))
# minus a_e in the contact (runs have G1 = g_e; one loop contains c_F = 1 + a_e).  LO without s^2 (1225).  Report: + (5/24) alpha^2 ln(1/alpha) m alpha^4.
import os, re, math
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(s): OUT.append(s); print(s)
t17 = open(os.path.join(D, '..', 'section-1217', 'out', 'ana1217.txt')).read()
def g(rx): return float(re.search(rx, t17).group(1))
Co, Cp, Xc, Xa = g(r'C o-Ps ([-+0-9.]+)'), g(r'C p-Ps ([-+0-9.]+)'), g(r'kontakt X ([-+0-9.]+)'), g(r'anihilacja ([-+0-9.]+) \(962')
assert 'nadsubtelna Ps 1S: +204678.173 MHz' in t17; H = Co - Cp
a = 7.2973525693e-3; ap = a / math.pi; X = a ** 4 * 1.2355899662e20 / 1e6; G = (2.00231930436 / 2) ** 2
LO = 7 / 12 * X; cLO, aLO = 4 / 7 * LO, 3 / 7 * LO
L1 = -ap * (8 / 9 + math.log(2) / 2) * X                      # one loop alpha^5
s640 = (X / 8) * (14 / 3) * (3 * a / (7 * math.pi)) * (-32 / 9 - 2 * math.log(2))
ae = cLO * (G - 1); L6 = 5 / 24 * a * a * math.log(1 / a) * X
P(f'X {X:.3f} MHz; LO 7/12 X {LO:.3f} (kontakt 4/7 {cLO:.3f}, anihilacja 3/7 {aLO:.3f}); jedna petla {L1:+.3f} (640 spinS(1) {s640:+.3f}); a_e w kontakcie {ae:+.3f}; alpha^6 ln {L6:+.3f} MHz')
P(f'kanaly 1217: o-Ps C {Co:+.3f} (LO z g_e: {cLO * G / 4 + aLO:+.3f}, {Co - cLO * G / 4 - aLO:+.3f}); p-Ps C {Cp:+.3f} (LO z g_e: {-3 * cLO * G / 4:+.3f}, {Cp + 3 * cLO * G / 4:+.3f})')
dyn = H - LO - ae
P(f'HFS toru {H:.3f} = LO {LO:.3f} + a_e {ae:+.3f} + dynamika {dyn:+.3f} MHz (kontakt {Xc - cLO * G:+.3f}, anihilacja {Xa - aLO:+.3f}; wzgl. {dyn / LO:+.2e})')
P(f'H1228d (|dynamika| / LO <= 2e-4): {"TAK" if abs(dyn / LO) <= 2e-4 else "NIE"}')
RIT, SR = 203389.1, 0.74; ENG = 203392.9295; EV = 4.135667696e-3; C = 299792.458
v = H + L1 - ae; v6 = v + L6
for lab, x in (('tor 1116 + jedna petla - a_e', v), ('to samo + alpha^6 ln (raport)', v6)):
    d = x - RIT
    P(f'  {lab}: {x:.3f} MHz = {C / x:.4f} mm = {x * EV:.4f} ueV; Ritter 1984 {RIT}({SR}): {d:+.3f} MHz = {d * EV * 1e3:+.2f} neV (z {d / SR:+.1f}, wzgl. {d / RIT:+.2e})')
P(f'  silnik (tabela 1223) {ENG - RIT:+.3f} MHz (z {(ENG - RIT) / SR:+.2f}); 1217 tor bez QED {H - RIT:+.3f} (z {(H - RIT) / SR:+.0f})')
P(f'H1228h (GLOWNA: |tor + jedna petla - a_e - Ritter| / Ritter <= 1e-4): {"TAK" if abs(v / RIT - 1) <= 1e-4 else "NIE"}')
open(os.path.join(D, 'out', 'ana1228.txt'), 'w').write('\n'.join(OUT) + '\n')
