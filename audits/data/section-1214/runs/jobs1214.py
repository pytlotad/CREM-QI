# Audit 1214: Ps 2^3P on the (2, 3/2) orbit in track 1116 WITH spin (local1214 = local1159 + SSD from 964): lines P_ZP_k2 / k4 of 1205 with
# G1 = g_e (1204 lines carried g_mu, irrelevant without spin), SOQ 1 (9/8 as 964/965), SSD 1, SPHI 0, AEPSI 0.  Planar spins along the normal:
# UP (+1/2, +1/2) and DN (-1/2, -1/2) give spin-orbit SO = (UP - DN)/2 and tensor T0 = (UP + DN)/2; AP (+1/2, -1/2) report (classical case a of 1212).
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
L = {l.split()[0]: l for l in subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1205', 'runs', 'jobs1205.py')], capture_output=True, text=True, check=True).stdout.splitlines()}
for name, k, m1, m2 in (('UP_k2', 'k2', .5, .5), ('DN_k2', 'k2', -.5, -.5), ('UP_k4', 'k4', .5, .5), ('AP_k2', 'k2', .5, -.5)):
    l = L['P_ZP_' + k]
    for a, b in ((' G1=2.00233184123 ', ' G1=2.00231930436 '), (' MS1=0 MS2=0 ', f' MS1={m1} MS2={m2} '), (' AEPSI=0 ', ' AEPSI=0 SOQ=1 SSD=1 ')):
        assert l.count(a) == 1, a; l = l.replace(a, b)
    assert ' SPHI=0 ' in l; print(name + l[l.index(' '):])
