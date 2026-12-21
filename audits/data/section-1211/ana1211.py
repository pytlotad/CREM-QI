# Audit 1211: line 2^3S1 - 2^1P1 of Ps (o-Ps -> p-Ps) in the prototype, no runs.  Singlet rule (S = 0, quantum): in 2^1P1 spin-orbit, tensor,
# contact and annihilation vanish, so E(2^1P1) = spinless P level and nu = base of 1205 (A from track 1116 + B + C of 965).
# Budget as 1201: model - measurement = (A + B - LO(A + B)) + (C - LO C) + (LO - measurement).
import os, re
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t)
t05 = open(os.path.join(D, '..', 'section-1205', 'out', 'ana1205.txt')).read(); t01 = open(os.path.join(D, '..', 'section-1201', 'out', 'ana1201.txt')).read()
m = re.search(r'baza = A \(tor 1116\) ([-+0-9.]+) \+ B ([-+0-9.]+) \+ C ([-+0-9.]+) = ([-+0-9.]+) MHz', t05); A, B, C, nu = (float(x) for x in m.groups())
ABlo = float(re.search(r'A \+ B \(S - P bez spinu.*?LO ([-+0-9.]+),', t01).group(1)); Clo = float(re.search(r'C \(kontakt \+ anihilacja 2S\) prototyp [-+0-9.]+, LO ([-+0-9.]+)', t01).group(1))
LO = float(re.search(r'baza prototyp [-+0-9.]+, LO ([-+0-9.]+)', t01).group(1))
MEAS, SIG, ENG = 11180.0, (5 ** 2 + 4 ** 2) ** .5, 11185.5368; MHZ = 4.135667696e-3
P(f'baza 1205: A {A:+.3f} + B {B:+.3f} + C {C:+.3f} = {nu:+.3f} MHz (suma {A + B + C:+.3f})')
P(f'nu(2^3S1 - 2^1P1) prototyp {nu:.3f} MHz = {299792.458 / nu:.4f} mm = {nu * MHZ:.4f} ueV; pomiar {MEAS} ({SIG:.1f}) MHz Ley et al., Hyperfine Interact. 89, 327 (1994)')
d = nu - MEAS; P(f'  prototyp - pomiar {d:+.3f} MHz ({d / MEAS:+.4f}, {d / SIG:+.1f} sigma, {d * MHZ:+.4f} ueV); silnik - pomiar {ENG - MEAS:+.4f} MHz ({(ENG - MEAS) / SIG:+.2f} sigma)')
e1, e2, e3 = (A + B) - ABlo, C - Clo, LO - MEAS
P(f'  budzet: A + B - LO {e1:+.3f} (LO {ABlo:+.3f}) + C - LO {e2:+.3f} (LO {Clo:+.3f}) + LO - pomiar {e3:+.3f} (LO {LO:+.3f}) = {e1 + e2 + e3:+.3f} MHz')
P(f"H1211b: {'TAK' if abs(e1 + e2 + e3 - d) <= 1e-3 and abs(A + B + C - nu) <= 2e-3 else 'NIE'} (budzet - (prototyp - pomiar) {e1 + e2 + e3 - d:+.2e})")
P(f"H1211r (GLOWNA): {'TAK' if abs(d / MEAS) <= .05 else 'NIE'} (|prototyp / pomiar - 1| {abs(d / MEAS):.4f}, prog 0,05)")
P('kanaly: przejscie o-Ps (2^3S1) -> p-Ps (2^1P1); regula singletu S = 0 (kwantowa) -- import; klasyczny czlon dipol-dipol antyrownoleglych spinow nie liczony')
open(os.path.join(D, 'out', 'ana1211.txt'), 'w').write('\n'.join(OUT) + '\n')
