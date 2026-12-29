# Audit 1410, post hoc (not a verdict): adiabatic ramp vs level curve A, compared by max L (f = 0 everywhere below threshold).
import sys, math, numpy as np
src = open('p1410.py').read().split('out = []')[0]
exec(src)
g0 = np.linspace(0, 2 * math.pi, 65)[:-1]
for Fv in (250.0, 1000.0):
    _, LmR = run_ode(Fv / VCM, 200, 20, g0)
    f, LmA = frac_A(Fv / VCM)
    print('rampa 200 okresow + 20: F %.0f V/cm  max L rampa %.4f (rozrzut po g0 %.4f-%.4f)  A %.4f  wzgl. %.4f'
          % (Fv, LmR.mean(), LmR.min(), LmR.max(), LmA, abs(LmR.mean() - LmA) / LmA))
