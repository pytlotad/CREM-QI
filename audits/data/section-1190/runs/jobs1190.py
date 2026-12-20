# Audit 1190: test of 1189 on 1S as circular orbit L = 1 (1125-1126; n 1, N0 1, E0 0).  SRET 1 + XRET 0, common U0 = KAPPA = KAPR = 0.05 x U*_H(1S)
# = 1.2946e-8 Ha (U*_H = (2/3) alpha^3 mu_H = 2.58922e-7 Ha), local1159 unchanged, TEND 100 000.
# HF0 / HF1: hydrogen 1S as L = 1, electron m_s +1/2 (lines C1P_F0 / C1P_F1 of 1126: W 0.4, F0 MS -0.5/+0.5, F1 +0.5/+0.5).  HK0: HF0 with XRET 1.
# P0: Ps without spin (K line of 1186 with N0 1, E0 0).  PF0 / PF1: Ps with spin MS as C1P (p-Ps / o-Ps).  KF0 / KF1: Ps with spin, base switches.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); U = '%.4e' % (-0.05 * 2.58922e-7)
def run(*a): return subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', *a)], capture_output=True, text=True, check=True).stdout.splitlines()
def sub(s, a, b, n=1): assert s.count(a) == n, (a, s.count(a)); return s.replace(a, b)
H = {l.split()[0]: l.split(' ', 1)[1] for l in run('section-1126', 'runs', 'jobs1126.py')}
def hwin(s): return sub(sub(sub(sub(s, ' XRET=1 ', ' XRET=0 '), ' SRET=0 ', ' SRET=1 '), 'KAPPA=-2.499000e-05', 'KAPPA=' + U), 'KAPR=-2.499000e-05', 'KAPR=' + U) + ' TEND=100000'
for t in ('F0', 'F1'): print(f'H{t} ' + hwin(H['C1P_' + t]))
print('HK0 ' + sub(hwin(H['C1P_F0']), ' XRET=0 ', ' XRET=1 '))
K = [l.split(' ', 1)[1] for l in run('section-1186', 'runs', 'jobs1186.py') if l.startswith('K ')][0]
K = sub(sub(K, ' N0=2.0 E0=0.8660254038 ', ' N0=1.0 E0=0.0 '), ' N0=2.0 E0=0.866025403784 ', ' N0=1.0 E0=0.0 ')
def pwin(s): return sub(sub(sub(s, ' XRET=1 ', ' XRET=0 '), 'KAPPA=-2e-07', 'KAPPA=' + U), 'KAPR=-2e-07', 'KAPR=' + U)
MS = {'F0': ('-0.5', '0.5'), 'F1': ('0.5', '0.5')}
def spin(s, ms): return sub(sub(sub(s, ' SPHI=0 ', ' SPHI=1 '), ' AEPSI=0 ', ' AEPSI=2 '), ' MS1=0 MS2=0 ', f' MS1={ms[0]} MS2={ms[1]} ')
print('P0 ' + pwin(K))
for t in ('F0', 'F1'): print(f'P{t} ' + pwin(spin(K, MS[t])))
for t in ('F0', 'F1'): print(f'K{t} ' + spin(K, MS[t]))
