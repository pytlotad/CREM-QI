# Audit 1433: B0 gate (probe reproduces 1432), B1 main (Ps with floor ~0 behaves like mumu), B2 report.
import re
OUT = '/home/teddy/Projekty/CREM-QI/audits/data/section-1433/out'
O32 = '/home/teddy/Projekty/CREM-QI/audits/data/section-1432/out'

def probe(tag):
    t = open(OUT + '/' + tag + '.txt').read()
    ev = {}
    for m in re.finditer(r'^EV run (\d+) (para|ortho) valid (\d) entry (\d) exposure_orbits (\S+) rmin_over_rstar (\S+) rmin_over_apair (\S+)$', t, re.M):
        ev[(int(m.group(1)), m.group(2))] = (int(m.group(4)), float(m.group(5)), float(m.group(6)), float(m.group(7)))
    s = {}
    for m in re.finditer(r'^SUM (para|ortho) entries (\d+)/(\d+) tau_orbits (\S+)$', t, re.M):
        s[m.group(1)] = (int(m.group(2)), int(m.group(3)), m.group(4))
    w = re.search(r'^WALL (\S+) s$', t, re.M)
    head = t.splitlines()[0] if t else ''
    return ev, s, (w.group(1) if w else None), head

def ref(fn):
    t = open(O32 + '/' + fn).read(); r = {}
    for ch in ('para', 'ortho'):
        m = re.search(r'^  ' + ch + r' ?: contact entries (\d+)/(\d+),(.*)$', t, re.M)
        tm = re.search(r'tau = (\S+) orbits', m.group(3))
        r[ch] = (int(m.group(1)), int(m.group(2)), tm.group(1) if tm else None)
    return r

A, B, C = probe('A_Ps'), probe('B_mumu'), probe('C_Ps_floor0')
for name, p in (('A_Ps', A), ('B_mumu', B), ('C_Ps_floor0', C)):
    print('==', name, '|', p[3], '| wall', p[2], 's')
    for k in sorted(p[0]):
        e = p[0][k]; print('  run %d %-5s entry %d exposure %.6g orbits  rmin/r* %.6g  rmin/a_pair %.6g' % (k[0], k[1], e[0], e[1], e[2], e[3]))
    print('  SUM', p[1])

ok0 = True
for p, fn in ((A, 'new_7Ps.txt'), (B, 'new_7mumu.txt')):
    r = ref(fn)
    for ch in ('para', 'ortho'):
        e, n, tau = p[1].get(ch, (None, None, None))
        rt = r[ch][2]
        good = (e, n) == r[ch][:2] and ((rt is None and float(tau) == 0.0) or (rt is not None and tau == rt))
        ok0 &= good
        print('B0 %-14s %-5s probe %s/%s tau %s | 1432 %d/%d tau %s  %s' % (fn, ch, e, n, tau, r[ch][0], r[ch][1], rt, 'ok' if good else 'NIE'))
print('B0 (bramka):', 'TAK' if ok0 else 'NIE')

ok1 = len(C[0]) == 8 and len(B[0]) == 8
for k in sorted(B[0]):
    b, c = B[0][k], C[0].get(k)
    if c is None: ok1 = False; continue
    good = b[0] == c[0] and (b[0] == 1 or abs(c[3] / b[3] - 1) <= 1e-3)
    ok1 &= good
    print('B1 run %d %-5s entry mumu %d Ps0 %d  rmin/a_pair mumu %.6g Ps0 %.6g  %s' % (k[0], k[1], b[0], c[0], b[3], c[3], 'ok' if good else 'NIE'))
print('B1 (GLOWNA):', 'TAK' if ok1 else 'NIE')
print('B2 (raport): rmin/a_pair A vs B i czasy zegarowe -- powyzej')
