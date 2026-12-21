# Audit 1197: control of the FSEG selection (1196) in P states.  local1196 unchanged, lines of 1124 + HFC=1 FSEG=1.
# NP0 / NP1 = 1124 N_F0 / N_F1: 2P1/2 as elliptic L = 1, m_s -1/2 (same orbit as 2S of 1126, electron spin flipped), F = 0 / F = 1.
# PP0 / PP1 = 1124 P_F0 / P_F1: 2P3/2 as circular L = 2, m_s +1/2.  References (HFC 0): archive runs1124.tar.xz.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
L = {l.split()[0]: l.split(' ', 1)[1] for l in subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1124', 'runs', 'jobs1124.py')], capture_output=True, text=True, check=True).stdout.splitlines()}
for k, s in (('NP0', 'N_F0'), ('NP1', 'N_F1'), ('PP0', 'P_F0'), ('PP1', 'P_F1')): print(k + ' ' + L[s] + ' HFC=1 FSEG=1')
