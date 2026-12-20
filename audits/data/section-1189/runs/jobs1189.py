# Audit 1189: SRET 1 (self-reaction returned) + XRET 0 (mutual LW field retarded, not returned), common U0 = KAPPA = KAPR = 0.05 x U*_H
# = 8.8989e-9 Ha (U*_H = 1.77978e-7 Ha, 1117), same state n 2 L 1 (2P1/2-type ellipse), local1159 unchanged, TEND 100 000.
# HF0 / HF1: hydrogen F = 0 / F = 1 (lines N_F0 / N_F1 of 1111).  P0: Ps without spin (K line of 1186).  PF0 / PF1: Ps with spin as the 1111
# lines (SPHI 1, AEPSI 2, MS1 MS2 = 0.5 -0.5 for F = 0 (p-Ps), -0.5 -0.5 for F = 1 (o-Ps)).  KF0 / KF1: controls for Ps with spin in base
# switches (SRET 1, XRET 1, U0 2e-7) -- Ps with spin on this track never run before.  HK0: hydrogen F = 0 at the same small U0 with XRET 1
# (no loss at all): does the lock hold at this U0 without the mutual term.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); U = '%.4e' % (-0.05 * 1.77978e-7)
def run(*a): return subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', *a)], capture_output=True, text=True, check=True).stdout.splitlines()
def sub(s, a, b, n=1): assert s.count(a) == n, (a, s.count(a)); return s.replace(a, b)
def win(s): return sub(sub(sub(s, ' XRET=1 ', ' XRET=0 '), 'KAPPA=-2e-07', 'KAPPA=' + U), 'KAPR=-2e-07', 'KAPR=' + U)
H = {l.split()[0]: l.split(' ', 1)[1] for l in run('section-1111', 'runs', 'jobs1111.py')}
for t in ('F0', 'F1'): print(f'H{t} ' + win(H['N_' + t]) + ' TEND=100000')
print('HK0 ' + sub(win(H['N_F0']), ' XRET=0 ', ' XRET=1 ') + ' TEND=100000')
K = [l.split(' ', 1)[1] for l in run('section-1186', 'runs', 'jobs1186.py') if l.startswith('K ')][0]
def spin(s, ms): return sub(sub(sub(s, ' SPHI=0 ', ' SPHI=1 '), ' AEPSI=0 ', ' AEPSI=2 '), ' MS1=0 MS2=0 ', f' MS1={ms[0]} MS2={ms[1]} ')
MS = {'F0': ('0.5', '-0.5'), 'F1': ('-0.5', '-0.5')}
print('P0 ' + win(K))
for t in ('F0', 'F1'): print(f'P{t} ' + win(spin(K, MS[t])))
for t in ('F0', 'F1'): print(f'K{t} ' + spin(K, MS[t]))
