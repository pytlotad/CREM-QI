# Audit 1384: double counting of order alpha^2 in the Ps lifetimes? The prototype torus shift d = L_eff - 1/2 (classical, ~1/C^2, 1381 / 1383) versus
# the alpha^2 terms of import #11 (paraRateQedFactor / orthoRateQedFactor, modules/physical_constants.hpp).  Pattern of 1266 (lines, alpha^6).
# Criteria C1-C3 -> verdict H1384k; variants A (tau1, no torus shift), B (classical shift replaces the alpha^2 terms of the import),
# C (both) against the measured lifetimes, p-Ps and o-Ps separately.  Offline, no runs.  python3 -B ana1384.py -> out/ana1384.txt.
import os, re, math
DD = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(DD, '..', '..', '..'); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
src = open(os.path.join(ROOT, 'modules', 'physical_constants.hpp')).read(); com = open(os.path.join(ROOT, 'modules', 'crem_trajectory.hpp')).read()
a = 7.2973525693e-3; ap = a / math.pi; Lg = math.log(1 / a)
# import #11 factors as in the code (checked textually below)
FP = dict(c1=5.0 - math.pi ** 2 / 4.0, l2=2.0, b2=5.1243); FO = dict(c1=10.286606, l2=-1.0 / 3.0, b2=45.06)
okP = '1.0-(5.0-pi*pi/4.0)*ap+2.0*a*a*std::log(1.0/a)+5.1243*ap*ap' in src; okO = '1.0-10.286606*ap-(a*a/3.0)*std::log(1.0/a)+45.06*ap*ap' in src
P(f'kod: czynnik p-Ps w physical_constants.hpp {okP}, o-Ps {okO}')
F = lambda f: 1 - f['c1'] * ap + f['l2'] * a * a * Lg + f['b2'] * ap * ap; F1 = lambda f: 1 - f['c1'] * ap
# torus shift at C = 137 (1381: weighted fit over U0, most precise) and its C scaling (1383)
t81 = open(os.path.join(DD, '..', 'section-1381', 'out', 'ana1381.txt')).read(); t83 = open(os.path.join(DD, '..', 'section-1383', 'out', 'ana1383.txt')).read()
D = {}
for ch in 'op':
    m = re.search(ch + r'-Ps: d = a \+ b U0: a ([-+.0-9e]+) \+- ([.0-9e+-]+),', t81); D[ch] = (float(m.group(1)), float(m.group(2)))
fits = re.findall(r'X = A \+ B/C\^2: A ([-+.0-9e]+) \+- ([.0-9e+-]+), B ([-+.0-9]+) \+- ([.0-9]+)', t83)
P(f'reszta torusu (1381, C 137): o-Ps d {D["o"][0]:+.4e} +- {D["o"][1]:.1e}, p-Ps d {D["p"][0]:+.4e} +- {D["p"][1]:.1e}')
P('skala z C (1383): ' + '; '.join(f'{nm}: A {float(x[0]):+.2e} +- {float(x[1]):.1e}, B {float(x[2]):+.3f} +- {float(x[3]):.3f}' for nm, x in zip(('roznica', 'wspolna'), fits)))
c1 = okP and okO and 'carried to' in com and 'order alpha^2' in com
c2 = FP['l2'] != FO['l2'] and FP['b2'] != FO['b2']
c3 = len(fits) == 2 and all(abs(float(x[0])) <= 2 * float(x[1]) for x in fits)
P(f'C1 (czlony alpha^2 importu #11 = pelny rzad alpha^2 tempa: log stanu zwiazanego + stala dwoch petli, wg komentarza kodu i zrodel): {c1}')
P(f'C2 (czlony alpha^2 importu zalezne od kanalu, czyli od spinu: p-Ps {FP["l2"]:+.4f} ln, {FP["b2"]} (a/pi)^2; o-Ps {FO["l2"]:+.4f} ln, {FO["b2"]}): {c2}')
P(f'C3 (przesuniecie torusu klasyczne i relatywistyczne: czesc stala A zgodna z zerem w obu czesciach przy 2 sigma, 1383): {c3}')
k = 'podwojne' if (c1 and c2 and c3) else 'rozne'
for ch, f in (('p', FP), ('o', FO)):
    d = D[ch][0]; qa = f['l2'] * a * a * Lg + f['b2'] * ap * ap
    P(f'{ch}-Ps: czlony alpha^2 importu w tempie {qa:+.4e} ({qa / (a * a):+.3f} alpha^2); przesuniecie torusu w tempie -2d {-2 * d:+.4e} ({-2 * d / (a * a):+.3f} alpha^2)')
TAU1 = dict(p=125.161446, o=142.045709); MEAS = dict(p=(125.142349, 0.026623, 'Al-Ramadhan, Gidley 1994'), o=(142.037384, 0.025836, 'Vallery i in. 2003'))
UNIT = dict(p='ps', o='ns'); S = {}
for v in 'ABC':
    S[v] = 0.0
    for ch, f in (('p', FP), ('o', FO)):
        d, ed = D[ch]; t1 = TAU1[ch]
        tau = t1 if v == 'A' else (t1 * F(f) / F1(f) * (1 + 2 * d) if v == 'B' else t1 * (1 + 2 * d))
        et = 0.0 if v == 'A' else t1 * 2 * ed; mv, me, ref = MEAS[ch]; z = (tau - mv) / math.hypot(me, et); S[v] += abs(z)
        P(f'wariant {v} {ch}-Ps: tau {tau:.6f} {UNIT[ch]} wobec {mv:.6f}({me * 1e6:.0f}) {UNIT[ch]} ({ref}): z {z:+.2f}')
    P(f'wariant {v}: suma |z| {S[v]:.2f}')
P(f'H1384k (GLOWNA): {k} (C1 i C2 i C3 -> podwojne)')
P('warianty: A = tau1 silnika (import #11 z alpha^2, bez przesuniecia torusu), B = przesuniecie torusu zamiast czlonow alpha^2 importu, C = oba')
P('kanaly: p-Ps, o-Ps -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1384.txt'), 'w').write('\n'.join(OUT) + '\n')
