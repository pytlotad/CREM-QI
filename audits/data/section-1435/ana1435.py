# Audit 1435: G0 gate, C0 control, C1 main, C2 report.
import re
OUT = '/home/teddy/Projekty/CREM-QI/audits/data/section-1435/out'
O33 = '/home/teddy/Projekty/CREM-QI/audits/data/section-1433/out'
EVRE = re.compile(r'^(EV|SUM) .*$', re.M)

def lines(path): return EVRE.findall(open(path).read()) and [m.group(0) for m in EVRE.finditer(open(path).read())]
def events(path):
    ev = {}
    for m in re.finditer(r'^EV run (\d+) (para|ortho) valid (\d) entry (\d) exposure_orbits (\S+) rmin_over_rstar (\S+) rmin_over_apair (\S+)$', open(path).read(), re.M):
        ev[(int(m.group(1)), m.group(2))] = (int(m.group(4)), float(m.group(5)), float(m.group(7)))
    return ev

g0 = lines(OUT + '/G_mumu.txt') == lines(O33 + '/B_mumu.txt')
print('G0 (bramka): G_mumu = 1433 B_mumu (EV, SUM):', 'TAK' if g0 else 'NIE')
c0 = lines(OUT + '/P0_Ps.txt') == lines(O33 + '/A_Ps.txt')
print('C0 (kontrola): P0_Ps (CUT 0) = 1433 A_Ps (EV, SUM):', 'TAK' if c0 else 'NIE')

A = events(O33 + '/A_Ps.txt')
c1 = True
for tag in ('S_mumu', 'Z_mumu', 'Rp_pp', 'Rt_tt'):
    E = events(OUT + '/' + tag + '.txt')
    print('==', tag)
    for k in sorted(A):
        e = E.get(k); a = A[k]
        same = e is not None and e[0] == a[0]
        if tag == 'S_mumu': c1 &= same
        print('  run %d %-5s entry %s (Ps %d)  exposure %s  rmin/a_pair %s (Ps %.6g)  %s' % (
            k[0], k[1], e[0] if e else '-', a[0], ('%.6g' % e[1]) if e else '-', ('%.6g' % e[2]) if e else '-', a[2], 'jak Ps' if same else 'inaczej'))
    for l in lines(OUT + '/' + tag + '.txt'):
        if l.startswith('SUM'): print('  ' + l)
print('C1 (GLOWNA): S_mumu wejscia jak Ps A w 8/8:', 'TAK' if c1 else 'NIE')
