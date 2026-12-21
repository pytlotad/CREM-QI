# Audit 1221: job lines "NAME|ENV|ARGS" for ../lock1221.cpp.  kappa = 0 (gauge source), tau T_r0/2, eps = U0 = 1e-3, 300 periods, GT 0.1.
import os
EPS = os.environ.get('EPS', '1e-3')
TOR = {'t01': (0.5, 1.0), 't02': (0.5, 2.0), 't11': (1.5, 1.0)}
print('K_k30_g0.01_t11|JR0=1.5 L0=1.0 GT=0.01 STEPS=2000 BRANCH=0 FP=0|1500 30 0.5 1 0 0')   # control: = archive 1180 K byte for byte
for t, (jr, L) in TOR.items():
    for chi, cn in (('0', 'c0'), ('3.141592653589793', 'cpi')):
        for dj, dn in ((0.0, 'e'), (0.15, 'p'), (-0.15, 'm')):
            print('P_%s_%s_%s|JR0=%.2f L0=%s GT=0.1 STEPS=2000 FP=1|300 0 0.5 1 %s %s' % (t, cn, dn, jr + dj, L, EPS, chi))
