# Audit 1217: Ps 1S hyperfine in track 1116 (local1215 unchanged): line S1_ZP_k4 / k8 of 1207 (Langer orbit (1, 1/2)) with G1 = g_e and DARW 1 DSEL 1
# (+ HFC 1 ANN 1 SPS 1 with spin) as in 962 / 1215.  B1_k4 spinless (Darwin only), O1_k4 / O1_k8 o-Ps (+1/2, +1/2), P1_k4 (+1/2, -1/2).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
L = {l.split()[0]: l for l in subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1207', 'runs', 'jobs1207.py')], capture_output=True, text=True, check=True).stdout.splitlines()}
CON = ' DARW=1 DSEL=1 HFC=1 ANN=1 SPS=1 '
for name, k, m1, m2, add in (('B1_k4', 'k4', 0, 0, ' DARW=1 DSEL=1 '), ('O1_k4', 'k4', .5, .5, CON), ('O1_k8', 'k8', .5, .5, CON), ('P1_k4', 'k4', .5, -.5, CON)):
    l = L['S1_ZP_' + k]
    for a, b in ((' G1=2.00233184123 ', ' G1=2.00231930436 '), (' MS1=0 MS2=0 ', f' MS1={m1} MS2={m2} '), (' AEPSI=0 ', ' AEPSI=0' + add)):
        assert l.count(a) == 1, a; l = l.replace(a, b)
    assert ' SPHI=0 ' in l and l.count(' N0=1.0 ') == 2; print(name + l[l.index(' '):])
