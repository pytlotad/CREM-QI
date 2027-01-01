# Audit 1437: G0 gate, E1 main (S entries as Ps A 8/8), E2 report (T).
import re
OUT = '/home/teddy/Projekty/CREM-QI/audits/data/section-1437/out'
O33 = '/home/teddy/Projekty/CREM-QI/audits/data/section-1433/out'
O35 = '/home/teddy/Projekty/CREM-QI/audits/data/section-1435/out'
def lines(p): return [m.group(0) for m in re.finditer(r'^(EV|SUM) .*$', open(p).read(), re.M)]
def events(p):
    return {(int(m.group(1)), m.group(2)): (int(m.group(3)), float(m.group(4)), float(m.group(5)))
            for m in re.finditer(r'^EV run (\d+) (para|ortho) valid \d entry (\d) exposure_orbits (\S+) rmin_over_rstar \S+ rmin_over_apair (\S+)$', open(p).read(), re.M)}
g0 = lines(OUT + '/G_mumu.txt') == lines(O33 + '/B_mumu.txt')
print('G0 (bramka): G = 1433 B_mumu:', 'TAK' if g0 else 'NIE')
A, S35 = events(O33 + '/A_Ps.txt'), events(O35 + '/S_mumu.txt')
res = {}
for tag in ('S_mumu', 'T_mumu'):
    E = events(OUT + '/' + tag + '.txt'); same = 0
    print('==', tag)
    for k in sorted(A):
        e = E.get(k); ok = e is not None and e[0] == A[k][0]; same += ok
        print('  run %d %-5s entry %s (Ps %d, 1435 S %d)  exposure %s  rmin/a_pair %s (Ps %.6g)%s' % (k[0], k[1], e[0] if e else '-', A[k][0], S35[k][0],
              ('%.6g' % e[1]) if e else '-', ('%.6g' % e[2]) if e else '-', A[k][2], '' if ok else '  inaczej'))
    for l in lines(OUT + '/' + tag + '.txt'):
        if l.startswith('SUM'): print('  ' + l)
    res[tag] = same
print('E1 (GLOWNA): S jak Ps %d/8 ->' % res['S_mumu'], 'TAK' if res['S_mumu'] == 8 else 'NIE')
print('E2 (raport): T jak Ps %d/8' % res['T_mumu'])
