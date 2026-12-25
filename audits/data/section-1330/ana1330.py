# Audit 1330: rules R1 (main, probe), R2 (regression); R3 = validation of the author.  python3 -B ana1330.py -> out/ana1330.txt
import os, re
H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, 'out'); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def probe(f):
    d = {}
    for l in open(os.path.join(O, f)):
        m = re.match(r'n (\d) .*HFS_kHz (\S+) centroid (\S+)', l)
        if m: d[int(m.group(1))] = (float(m.group(2)), float(m.group(3)))
        if l.startswith('zemach_kHz'): d['Z'] = float(l.split()[1])
    return d
N, E, F = probe('p1330_new.txt'), probe('p1330_eides.txt'), probe('p1330_rz1086.txt')
HEL, KOL, KOLU = 1420405.751768, 177556.8343, 0.0067   # Hellwig 1970 (kHz); Kolachevsky 2009 2S (kHz, uncertainty)
UEV = 4.135667696e-6   # ueV per kHz
for t, d in (('new (r_Z 1,045)', N), ('EIDES', E), ('r_Z 1,086', F)):
    P(f'{t}: Zemach {d["Z"]:+.4f} kHz; 1S {d[1][0]:.6f} kHz (centroid {d[1][1]:.1e}), 2S {d[2][0]:.6f} kHz, 3S {d[3][0]:.6f} kHz')
    P(f'   1S - Hellwig {d[1][0] - HEL:+.4f} kHz = {(d[1][0] - HEL) * UEV:+.3e} ueV = {(d[1][0] - HEL) / HEL * 1e6:+.3f} ppm; '
      f'2S - Kolachevsky {d[2][0] - KOL:+.4f} kHz ({(d[2][0] - KOL) / KOLU:+.1f} sigma, {(d[2][0] - KOL) / KOL * 1e6:+.3f} ppm)')
r1 = (abs(N[1][0] - 1420403.47) <= 0.05 and abs(N[2][0] - 177556.55) <= 0.02 and E[1][0] == 1420399.280851 and E[2][0] == 177556.029231
      and abs(F[1][0] - 1420401.28) <= 0.05 and all(abs(d[n][1]) < 1e-6 for d in (N, E, F) for n in (1, 2, 3)))
reg = [l.split() for l in open(os.path.join(O, 'regression1330.txt'))]
P('== regresja: ' + '; '.join(' '.join(x[2:]) for x in reg))
r2 = all(x[4] == 'SAME' for x in reg)
P(f'R1 (GLOWNA): {"TAK" if r1 else "NIE"}'); P(f'R2: {"TAK" if r2 else "NIE"}'); P('R3: walidacja autora (runs/val.sh)')
open(os.path.join(O, 'ana1330.txt'), 'w').write('\n'.join(OUT) + '\n')
