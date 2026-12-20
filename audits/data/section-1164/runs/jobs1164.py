# Audit 1164: track-1116 2P for muonium (antimuon + electron): 1157 lines with M1 = m_mu/m_e, G1 = g_mu, W, DX from WAUTO 1 (local1159),
# GAM scaled with mu (A ~ mu), N started nominally (J 2, L 1; as K of 1111) instead of the hydrogen-corrected start.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
L = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1157', 'runs', 'jobs1157.py')], capture_output=True, text=True, check=True).stdout.splitlines()
assert len(L) == 4
M1, G1 = 206.768282702, 2.00233184123
GAM = 7.559e-9 * (M1 / (M1 + 1)) / (1836.15267343 / 1837.15267343)
for l in L:
    rp = [(' W=0.5 DX=0.1 ', ' WAUTO=1 '), (' GAM=7.559e-9 ', ' GAM=%.6e ' % GAM), (' MODE=1 ', ' MODE=1 M1=%.9f G1=%.11f ' % (M1, G1))]
    if l.startswith('N'): rp.append((' N0=2.0006454 E0=0.866118191869 ', ' N0=2.0 E0=0.8660254038 '))
    for a, b in rp:
        assert l.count(a) == 1, (a, l[:30]); l = l.replace(a, b)
    print('M' + l)
