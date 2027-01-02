# Audit 1440: F0 gate, F1 (main), F2 report.
import math
O = '/home/teddy/Projekty/CREM-QI/audits/data/section-1440/out'
O39 = '/home/teddy/Projekty/CREM-QI/audits/data/section-1439/out'
def load(fn):
    d = {'ev': {}, 'sum': {}, 'sum4': {}}
    for l in open(fn):
        f = l.split()
        if not f: continue
        if f[0] == 'EV': d['ev'][(int(f[2]), f[3])] = dict(entry=int(f[7]), exp=float(f[9]), rmin=float(f[13]))
        if f[0] in ('SUM', 'SUM4'):
            k, n = f[3].split('/'); d[f[0].lower()][f[1]] = dict(k=int(k), n=int(n), T=float(f[5]), tau=f[9])
        if f[0] == 'WALL': d['wall'] = f[1]
    return d
F = load(O + '/Ps_floor0.txt'); P = load(O39 + '/Ps.txt'); M = load(O39 + '/mumu.txt')
s4 = F['sum4']; got = ((s4['para']['k'], s4['para']['n'], s4['para']['tau']), (s4['ortho']['k'], s4['ortho']['n'], s4['ortho']['tau']))
F0 = got == ((4, 4, '1.03014'), (2, 4, '46726.6'))
print('F0 (bramka): SUM4 %s vs 1433 C ((4,4,1.03014),(2,4,46726.6)) ->' % (got,), 'TAK' if F0 else 'NIE')
same = [i for i in range(16) if F['ev'][(i, 'para')]['entry'] == M['ev'][(i, 'para')]['entry']]
F1 = len(same) >= 15
print('F1 (GLOWNA): kanal p jak mumu 1439 w %d/16 (rozne: %s) ->' % (len(same), [i for i in range(16) if i not in same]), ('TAK' if F1 else 'NIE') + ('' if F0 else ' (F0 NIE: bez wniosku)'))
def ptest(k1, T1, k2, T2):
    n = k1 + k2; q = T1 / (T1 + T2)
    pr = [math.comb(n, i) * q**i * (1 - q)**(n - i) for i in range(n + 1)]
    return min(1.0, sum(x for x in pr if x <= pr[k1] * (1 + 1e-9)))
print('== F2 (raport)')
for c in ('para', 'ortho'):
    a = F['sum'][c]
    print('  %-5s Ps bez oslony %d/%d ekspozycja %.5g orb tau %s orb' % (c, a['k'], a['n'], a['T'], a['tau']))
    for nm, X in (('Ps 1439', P), ('mumu 1439', M)):
        b = X['sum'][c]
        js = sum(F['ev'][(i, c)]['entry'] == X['ev'][(i, c)]['entry'] for i in range(16))
        print('        vs %-9s %d/%d  per bieg jak %d/16  test Poissona p = %.4g' % (nm, b['k'], b['n'], js, ptest(a['k'], a['T'], b['k'], b['T'])))
print('  biegi 5, 6, 8, 10, 13 kanal p: (wejscie, ekspozycja, r_min/a) bez oslony | Ps 1439 | mumu 1439')
for i in (5, 6, 8, 10, 13):
    row = []
    for X in (F, P, M):
        e = X['ev'][(i, 'para')]; row.append('%d %.4g %.4g' % (e['entry'], e['exp'], e['rmin']))
    print('    bieg %2d: %s' % (i, ' | '.join(row)))
p, o = F['sum']['para'], F['sum']['ortho']
if p['k'] and o['k']:
    r = float(o['tau']) / float(p['tau'])
    print('  tau_o/tau_p bez oslony %.6g (z oslona 1439: %.6g); pomiar 1135,0 -> model/pomiar %.4g' % (r, float(P['sum']['ortho']['tau']) / float(P['sum']['para']['tau']), r / 1135.0))
print('  WALL', F.get('wall'))
