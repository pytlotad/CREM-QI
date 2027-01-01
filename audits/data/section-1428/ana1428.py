# Audit 1428: verdicts R1, R2, R3 (report); R4 from out/validation1428.txt when present.
import re, math, os
O = '/home/teddy/Projekty/CREM-QI/audits/data/section-1428/out/'
P = print; reg = dict(((m.group(1), m.group(2)), m.group(3)) for m in re.finditer(r'^old vs (\S+) (\S+) (SAME|DIFF)$', open(O + 'regression1428.txt').read(), re.M))
for k, v in sorted(reg.items()): P('old vs %s %s %s' % (k[0], k[1], v))
base = ['1', '2', 'L2', '5Ps', '5H', '6', '5mumu', '6mumu']; allt = base + ['5pp', '6pp', '5tt', '6tt']
R1 = all(reg.get(('new', t)) == 'SAME' for t in base); R2 = all(reg.get(('new_off', t)) == 'SAME' for t in allt)
P('R1 (GLOWNA) %s; R2 %s' % ('TAK' if R1 else 'NIE', 'TAK' if R2 else 'NIE'))
FR = {'6pp': 0.4999848598567178, '6tt': 0.4999988266724009}
for t in ('6pp', '6tt'):
    P('%s: %s' % (t, reg.get(('new', t))))
    for v in ('old', 'new'):
        for l in open(O + '%s_%s.txt' % (t, v)):
            if re.search(r'^\s*(para |ortho):', l) or 'generator self-test' in l or 'lifetime' in l.lower(): P('   %s | %s' % (v, l.rstrip()))
    txt = open(O + '%s_new.txt' % t).read(); m = re.search(r'ortho:.*?e\+ e- (\d+), mu\+ mu- (\d+)', txt)
    if m:
        ne, nm = int(m.group(1)), int(m.group(2)); n = ne + nm; f = FR[t]; sd = math.sqrt(n * f * (1 - f)) if n else 0
        z = (nm - n * f) / sd if sd else float('nan')
        P('   udzial mu: %d / %d = %.4f (oczekiwany %.5f, z %+.2f) -> %s' % (nm, n, nm / n if n else 0, f, z, 'TAK' if abs(z) <= 3 else 'NIE'))
    else: P('   brak linii ortho z e+ e- / mu+ mu- w wydruku')
for t in ('5pp', '5tt'): P('%s (raport): %s' % (t, reg.get(('new', t))))
if os.path.exists(O + 'validation1428.txt'):
    v = open(O + 'validation1428.txt').read().splitlines()
    P('R4: ' + ' | '.join(x for x in v if 'PASS' in x or 'FAIL' in x or x.startswith('EXIT'))[-400:])
