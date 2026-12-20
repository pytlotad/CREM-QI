# Audit 1175: contact distance of the annihilation rule (1050), d = r1 + r2 with r_i = Z_i^2 e^2/(m_i c^2), against the condition
# |V(d)| = Z1 Z2 e^2 / d = mu c^2.  Symbolic identity, domain of the pair condition (681), numbers per pair.  No runs.  Writes out/ana1175.txt.
import random
from mpmath import mp, mpf
mp.dps = 40; OUT = []
def P(t): OUT.append(t); print(t)
random.seed(1175); worst = mpf(0); worstZ = mpf(0)
for _ in range(1000):
    m1, m2 = mpf(10) ** random.uniform(-3, 4), mpf(10) ** random.uniform(-3, 4); Z = mpf(random.randint(1, 5)); mu = m1 * m2 / (m1 + m2)
    worst = max(worst, abs((Z * Z / m1 + Z * Z / m2) / (Z * Z / mu) - 1))
    Z1, Z2 = mpf(random.randint(1, 5)), mpf(random.randint(1, 5))
    if Z1 != Z2: worstZ = max(worstZ, abs((Z1 * Z1 / m1 + Z2 * Z2 / m2) / (Z1 * Z2 / mu) - 1))
P(f'== d_sum / d_V = (Z1^2/m1 + Z2^2/m2) / (Z1 Z2 (1/m1 + 1/m2)); przy Z1 = Z2: 1 (1000 losowan mas 1e-3..1e4: max |stosunek - 1| = {float(worst):.1e})')
P(f'   przy Z1 != Z2: rozne (max |stosunek - 1| w losowaniu {float(worstZ):.3f})')
gam = 1 + mpf(1) / 4
P(f'== spadek z spoczynku do d (m1 = m2 = m, Z1 = Z2): 2 gamma m c^2 - mu c^2 = 2 m c^2 -> gamma = 1 + mu/(2m) = {gam}; energia kinetyczna razem 2 (gamma - 1) m c^2 = {2 * (gam - 1)} m c^2 = mu c^2')
okI = worst < mpf(10) ** -30
# pairs of the engine (1050 check list) -- annihilation only for particle-antiparticle (681)
me = 1.0; mmu = 206.768282702; mp = 1836.15267343; MeV = 0.51099895000; re_fm = 2.8179403262
pairs = [('e+ e- (Ps)', me, me, 1, 1, True), ('mu+ mu-', mmu, mmu, 1, 1, True), ('p pbar', mp, mp, 1, 1, True), ('mu+ e- (Mu)', mmu, me, 1, 1, False), ('p e- (H)', mp, me, 1, 1, False)]
P('== pary (warunek pary 681: anihiluja tylko czastka-antyczastka); d w fm, |V(d)| = mu c^2 w MeV')
diffs = []
for nm, a, b, za, zb, ann in pairs:
    m = a * b / (a + b); d1 = re_fm * (za * za / a + zb * zb / b); d2 = re_fm * za * zb / m; diffs.append((nm, ann, abs(d1 / d2 - 1)))
    P(f'   {nm:13s} anihilacja {"tak" if ann else "nie"}: r1 + r2 {d1:.6f} fm, e^2/(mu c^2) {d2:.6f} fm, wzgl. {d1 / d2 - 1:+.1e}; mu c^2 {m * MeV:.6f} MeV')
P('   uwaga: pary o roznych |Z| (np. jadra z Z > 1 z antyczastka innego rodzaju) nie spelniaja warunku pary -- poza zakresem reguly')
okP = all(dd < 1e-12 for nm, ann, dd in diffs if ann)
P(f'H1175i: {"TAK" if okI else "NIE"} (r1 + r2 = e^2/(mu c^2) dla dowolnych mas przy Z1 = Z2)')
P(f'H1175p: {"brak roznicy" if okP else "roznica"} w zakresie reguly (wszystkie pary anihilujace) -> {"przeformulowanie, bez nowego przewidywania" if okP else "przewidywanie do sprawdzenia"}')
open('out/ana1175.txt', 'w').write('\n'.join(OUT) + '\n')
