# Audit 1215: Ps 2S parts B (Darwin, DARW) and C (contact HFC + virtual annihilation ANN) in track 1116 (local1215 = local1214 + ANN from 962): lines ZP_k2 / k4
# of 1204 (S orbit (2, 1/2)) with G1 = g_e, DARW 1 DSEL 1 (+ HFC 1 ANN 1 SPS 1 with spin) as in the 962-965 P/S lines.  B_k2 spinless (Darwin only),
# O_k2 / O_k4 o-Ps (+1/2, +1/2), Pp_k2 p-Ps-like (+1/2, -1/2: SS = -3/4, no annihilation).  Reference: spinless ZP_k2 / ZP_k4 of 1204.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
L = {l.split()[0]: l for l in subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1204', 'runs', 'jobs1204.py')], capture_output=True, text=True, check=True).stdout.splitlines()}
CON = ' DARW=1 DSEL=1 HFC=1 ANN=1 SPS=1 '
for name, k, m1, m2, add in (('B_k2', 'k2', 0, 0, ' DARW=1 DSEL=1 '), ('O_k2', 'k2', .5, .5, CON), ('O_k4', 'k4', .5, .5, CON), ('Pp_k2', 'k2', .5, -.5, CON)):
    l = L['ZP_' + k]
    for a, b in ((' G1=2.00233184123 ', ' G1=2.00231930436 '), (' MS1=0 MS2=0 ', f' MS1={m1} MS2={m2} '), (' AEPSI=0 ', ' AEPSI=0' + add)):
        assert l.count(a) == 1, a; l = l.replace(a, b)
    assert ' SPHI=0 ' in l and l.count(' E0=0.968245836552 ') == 2; print(name + l[l.index(' '):])
