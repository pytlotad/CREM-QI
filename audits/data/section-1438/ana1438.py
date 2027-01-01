# Audit 1438: R1 (main), R2, R3, R4 report, R5 validation.
import os, re
OUT = '/home/teddy/Projekty/CREM-QI/audits/data/section-1438/out'
reg = [l.split() for l in open(OUT + '/regression1438.txt') if l.strip()]
for l in reg: print('  ' + ' '.join(l))
r1 = [l for l in reg if l[0] == 'R1']; r2 = [l for l in reg if l[0] == 'R2']
R1 = len(r1) == 8 and all(l[-1] == 'SAME' for l in r1); R2 = len(r2) == 5 and all(l[-1] == 'SAME' for l in r2)
print('R1 (GLOWNA):', 'TAK' if R1 else 'NIE'); print('R2:', 'TAK' if R2 else 'NIE')
def ch7(fn):
    t = open(OUT + '/' + fn).read(); r = {}
    for c in ('para', 'ortho'):
        m = re.search(r'^  ' + c + r' ?: contact entries (\d+)/(\d+),(.*)$', t, re.M)
        tm = re.search(r'tau = (\S+) orbits', m.group(3)) if m else None
        r[c] = (int(m.group(1)), int(m.group(2)), tm.group(1) if tm else None) if m else None
    return r
n = ch7('new_7mumu.txt')
R3 = n['para'] is not None and n['para'][:2] == (4, 4) and n['ortho'][:2] == (3, 4)
print('R3: new 7mumu para %s orto %s (1437 T: 4/4 tau 1.78704, 3/4 tau 43.8731) ->' % (n['para'], n['ortho']), 'TAK' if R3 else 'NIE')
print('== R4 (raport)')
for t in ('7mumu', '7pp', '7tt'):
    for v in ('old', 'new', 'new_leg'):
        fn = '%s_%s.txt' % (v, t)
        if os.path.exists(OUT + '/' + fn): print('  %-18s para %s  orto %s' % (fn, ch7(fn)['para'], ch7(fn)['ortho']))
for t in ('6mumu', '6pp'):
    for v in ('old', 'new'):
        fn = '%s_%s.txt' % (v, t)
        if not os.path.exists(OUT + '/' + fn): continue
        keep = [l.rstrip() for l in open(OUT + '/' + fn) if re.search(r'tau|lifetime|median|channel|e\+ ?e-|mu\+ ?mu-|2 gamma|3 gamma', l)]
        print('  %s:' % fn); [print('     ' + l[:160]) for l in keep[:14]]
v = OUT + '/validation1438.txt'
if os.path.exists(v):
    t = open(v).read(); print('R5:', 'TAK' if ('validation verdict: PASS' in t and 'EXIT 0' in t) else 'NIE')
else: print('R5: czeka na walidacje autora')
