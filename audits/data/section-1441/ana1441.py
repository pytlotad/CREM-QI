# Audit 1441: G0 gate, M1 (main), M2, M3, M4 report.
import math
O = '/home/teddy/Projekty/CREM-QI/audits/data/section-1441/out'
O39 = '/home/teddy/Projekty/CREM-QI/audits/data/section-1439/out'
def load(fn):
    d = {'ev': {}, 'sum': {}, 'lines': []}
    for l in open(fn):
        f = l.split()
        if not f: continue
        if f[0] in ('EV', 'SUM', 'SUM4'): d['lines'].append(l)
        if f[0] == 'pair': d['head'] = l.strip()
        if f[0] == 'EV': d['ev'][(int(f[2]), f[3])] = dict(entry=int(f[7]), exp=float(f[9]), rmin=float(f[13]))
        if f[0] == 'SUM':
            k, n = f[3].split('/'); d['sum'][f[1]] = dict(k=int(k), n=int(n), T=float(f[5]), tau=f[9])
    return d
G = load(O + '/G_mumu.txt'); LM = load(O + '/L_mumu.txt'); LT = load(O + '/L_tt.txt'); Z = load(O + '/Z_Ps.txt')
P = load(O39 + '/Ps.txt'); M = load(O39 + '/mumu.txt'); T = load(O39 + '/tt.txt')
G0 = G['lines'] == M['lines'] and len(G['lines']) == 36
print('G0 (bramka): G_mumu = 1439 mumu (EV, SUM, SUM4; %d linii) ->' % len(G['lines']), 'TAK' if G0 else 'NIE')
def like(A, B, c): return [i for i in range(16) if A['ev'][(i, c)]['entry'] == B['ev'][(i, c)]['entry']]
def verdict(name, A, B, ref):
    s = like(A, B, 'para'); ok = len(s) >= 15
    print('%s: kanal p jak %s w %d/16 (rozne %s) ->' % (name, ref, len(s), [i for i in range(16) if i not in s]), ('TAK' if ok else 'NIE') + ('' if G0 else ' (G0 NIE: audyt niewazny)'))
    return ok
verdict('M1 (GLOWNA) L_mumu', LM, P, 'Ps 1439'); verdict('M2 L_tt', LT, P, 'Ps 1439'); verdict('M3 Z_Ps', Z, M, 'mumu 1439')
def ptest(k1, T1, k2, T2):
    n = k1 + k2; q = T1 / (T1 + T2)
    pr = [math.comb(n, i) * q**i * (1 - q)**(n - i) for i in range(n + 1)]
    return min(1.0, sum(x for x in pr if x <= pr[k1] * (1 + 1e-9)))
print('== M4 (raport)')
for nm, A in (('L_mumu', LM), ('L_tt', LT), ('Z_Ps', Z)):
    print('  ' + nm + ': ' + A['head'])
    for c in ('para', 'ortho'):
        a = A['sum'][c]; line = '     %-5s %2d/%d ekspozycja %.5g orb tau %s orb' % (c, a['k'], a['n'], a['T'], a['tau'])
        for rn, R in (('Ps', P), ('mumu', M), ('tt', T)):
            b = R['sum'][c]; line += ' | vs %s 1439 %d/16 per bieg %d/16 p=%.3g' % (rn, b['k'], len(like(A, R, c)), ptest(a['k'], a['T'], b['k'], b['T']))
        print(line)
    p, o = A['sum']['para'], A['sum']['ortho']
    if p['k'] and o['k']:
        r = float(o['tau']) / float(p['tau']); print('     tau_o/tau_p %.6g' % r + ('  (pomiar 1135,0 -> model/pomiar %.4g; 1439 z petla 204631)' % (r / 1135.0) if nm == 'Z_Ps' else ''))
print('  biegi 5, 6, 8, 10, 13 kanal p (wejscie, ekspozycja, r_min/a): L_mumu | L_tt | Z_Ps | Ps 1439 | mumu 1439')
for i in (5, 6, 8, 10, 13):
    print('    bieg %2d: ' % i + ' | '.join('%d %.4g %.4g' % (X['ev'][(i, 'para')]['entry'], X['ev'][(i, 'para')]['exp'], X['ev'][(i, 'para')]['rmin']) for X in (LM, LT, Z, P, M)))
