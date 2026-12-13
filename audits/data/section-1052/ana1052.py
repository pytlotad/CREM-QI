#!/usr/bin/env python3
# Audit 1052: theory of nu0 (Ps 2^3S_1 - 2^3P_0) from the primary source (Gurung et al., PRL 125, 073002 (2020), APS abstract)
# against the model's records; engine nu0 from section-1014.  Rule: prereg1052.txt.
import os, sys, math
D = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(D, '..')
def src(path, text):
    with open(os.path.join(R, path)) as f:
        if text not in f.read(): sys.exit('SOURCE CHECK FAILED: %r not in %s' % (text, path))
src('section-1014/out/ana1014.txt', 'nu0          18496.1222 -> 18498.4108')
src('../../Model.md', 'Karshenboim 2004: 18 498,25 / 13 012,41 / 8 625,70 MHz')
eng = 18498.4108; meas, sm = 18501.02, 0.61; th, st = 18498.25, 0.08; th_model = 18498.25
out = []; P = out.append
P('Audyt 1052 -- teoria nu0 ze zrodla pierwotnego')
d = meas - th; s = math.hypot(sm, st)
P('pomiar Gurung i in. 2020 %.2f(%.2f) MHz, teoria (abstrakt) %.2f(%.2f) MHz: roznica %+.2f MHz / %.3f = %.2f sigma' % (meas, sm, th, st, d, s, d / s))
P('teoria w Model.md (Karshenboim 2004) %.2f MHz, roznica %+.3f MHz' % (th_model, th - th_model))
de = eng - th
P('silnik %.4f MHz - teoria = %+.4f MHz = %+.2f sigma teorii; silnik - pomiar = %+.4f MHz = %+.2f sigma pomiaru (1046: -4.28)' % (eng, de, de / st, eng - meas, (eng - meas) / sm))
h, c = 6.62607015e-34, 299792458.0; e = 1.602176634e-19
f = eng * 1e6
P('nu0 silnika: %.4f MHz = %.4f mm = %.6f ueV; silnik - teoria %+.4f MHz = %+.5f ueV' % (eng, c / f * 1e3, h * f / e * 1e6, de, h * de * 1e6 / e * 1e6))
P('H1052t (teoria = Model.md do 0,005 MHz): %s' % ('TAK' if abs(th - th_model) < 0.005 else 'NIE'))
P('H1052d (rozbieznosc w [4,4; 4,6] sigma): %s (%.2f)' % ('TAK' if 4.4 <= d / s <= 4.6 else 'NIE', d / s))
P('H1052e (|silnik - teoria| < 3 sigma teorii): %s (%+.2f)' % ('TAK' if abs(de) < 3 * st else 'NIE', de / st))
P('H1052n (nowszy pomiar nu0 znaleziony): NIE (wyszukiwanie rozszerzone, prereg)')
txt = '\n'.join(out) + '\n'; open(os.path.join(D, 'out', 'ana1052.txt'), 'w').write(txt); print(txt)
