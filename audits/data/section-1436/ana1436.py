# Audit 1436: D0 gate (own-g override = 1433 A), M1 main (muon g flips at least one entry), M2 report.
import re
OUT = '/home/teddy/Projekty/CREM-QI/audits/data/section-1436/out'
O33 = '/home/teddy/Projekty/CREM-QI/audits/data/section-1433/out'
O35 = '/home/teddy/Projekty/CREM-QI/audits/data/section-1435/out'
def lines(p): return [m.group(0) for m in re.finditer(r'^(EV|SUM) .*$', open(p).read(), re.M)]
def events(p):
    return {(int(m.group(1)), m.group(2)): (int(m.group(3)), float(m.group(4)), float(m.group(5)))
            for m in re.finditer(r'^EV run (\d+) (para|ortho) valid \d entry (\d) exposure_orbits (\S+) rmin_over_rstar \S+ rmin_over_apair (\S+)$', open(p).read(), re.M)}
print(open(OUT + '/D_Ps_ownG.txt').readline().strip(), '|', open(OUT + '/M_Ps_muonG.txt').readline().strip())
d0 = lines(OUT + '/D_Ps_ownG.txt') == lines(O33 + '/A_Ps.txt')
print('D0 (bramka): D = 1433 A_Ps:', 'TAK' if d0 else 'NIE')
A, M, S = events(O33 + '/A_Ps.txt'), events(OUT + '/M_Ps_muonG.txt'), events(O35 + '/S_mumu.txt')
flips = 0
for k in sorted(A):
    a, m, s = A[k], M.get(k), S.get(k)
    f = m is None or m[0] != a[0]; flips += f
    print('  run %d %-5s entry A %d  M %s  mumu_S %s | M exposure %s rmin/a_pair %s (A %.6g)%s' % (k[0], k[1], a[0], m[0] if m else '-', s[0] if s else '-',
          ('%.6g' % m[1]) if m else '-', ('%.6g' % m[2]) if m else '-', a[2], '  ZMIANA' if f else ''))
for l in lines(OUT + '/M_Ps_muonG.txt'):
    if l.startswith('SUM'): print('  M ' + l)
print('M1 (GLOWNA): zmienione flagi wejscia %d/8 ->' % flips, 'TAK' if flips >= 1 else 'NIE')
