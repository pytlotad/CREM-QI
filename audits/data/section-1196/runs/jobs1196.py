# Audit 1196: local1196 (local1193 + FSEG: Fermi contact once per period of an S state chosen by l = |L| - m_s - 1/2 = 0).  Lines unchanged + HFC=1 FSEG=1.
# Hydrogen (1126, W 0.4, XRET 1, SRET 0): HC0 / HC1 = C1P_F0 / C1P_F1 (1S as circular L = 1, m_s +1/2, F = 0 / F = 1); HS0 / HS1 = S2P_F0 / S2P_F1
# (2S as L = 1, m_s +1/2); HM0 = C1M_F0 (L = 1, m_s -1/2 -> l = 1, control: no contact).  References: archive runs1126.tar.xz (HFC 0).
# Ps (1190 KF0 / KF1, base switches, 1S as circular L = 1, p-Ps / o-Ps): PK0 / PK1.  References: archive runs1190.tar.xz.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__))
def run(*a): return {l.split()[0]: l.split(' ', 1)[1] for l in subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', *a)], capture_output=True, text=True, check=True).stdout.splitlines()}
H = run('section-1126', 'runs', 'jobs1126.py'); P = run('section-1190', 'runs', 'jobs1190.py'); X = ' HFC=1 FSEG=1'
for k, s in (('HC0', H['C1P_F0']), ('HC1', H['C1P_F1']), ('HS0', H['S2P_F0']), ('HS1', H['S2P_F1']), ('HM0', H['C1M_F0']), ('PK0', P['KF0']), ('PK1', P['KF1'])): print(k + ' ' + s + X)
