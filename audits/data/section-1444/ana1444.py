# Audit 1444: R1 (main), R2, R3, R4 report, R5 validation.
import os, re, math, difflib
OUT = '/home/teddy/Projekty/CREM-QI/audits/data/section-1444/out'
O39 = '/home/teddy/Projekty/CREM-QI/audits/data/section-1439/out'
reg = [l.split() for l in open(OUT + '/regression1444.txt') if l.strip()]
for l in reg: print('  ' + ' '.join(l))
r1 = [l for l in reg if l[0] == 'R1']; r2 = [l for l in reg if l[0] == 'R2']
R1 = len(r1) == 7 and all(l[-1] == 'SAME' for l in r1)
def load(fn):
    d = {'ev': {}, 'sum': {}, 'lines': []}
    for l in open(fn):
        f = l.split()
        if not f: continue
        if f[0] in ('EV', 'SUM', 'SUM4'): d['lines'].append(l)
        if f[0] == 'EV': d['ev'][(int(f[2]), f[3])] = dict(entry=int(f[7]), exp=float(f[9]), rmin=float(f[13]))
        if f[0] == 'SUM':
            k, n = f[3].split('/'); d['sum'][f[1]] = dict(k=int(k), n=int(n), T=float(f[5]), tau=f[9])
    return d
PN = load(OUT + '/probe_new.txt'); PL = load(OUT + '/probe_leg.txt'); P39 = load(O39 + '/Ps.txt'); M39 = load(O39 + '/mumu.txt')
probe_leg_same = PL['lines'] == P39['lines'] and len(PL['lines']) == 36
R2 = len(r2) == 6 and all(l[-1] == 'SAME' for l in r2) and probe_leg_same
print('R1 (GLOWNA): pary inne niz Ps old = new 7/7 ->', 'TAK' if R1 else 'NIE')
print('R2: new_leg = old %s; sonda new_leg = Ps 1439 (%d linii) %s ->' % (sum(l[-1] == 'SAME' for l in r2), len(PL['lines']), probe_leg_same), 'TAK' if R2 else 'NIE')
s = [i for i in range(16) if PN['ev'][(i, 'para')]['entry'] == M39['ev'][(i, 'para')]['entry']]
print('R3: sonda new Ps kanal p jak mumu 1439 w %d/16 (rozne %s) ->' % (len(s), [i for i in range(16) if i not in s]), 'TAK' if len(s) >= 15 else 'NIE')
def ptest(k1, T1, k2, T2):
    n = k1 + k2; q = T1 / (T1 + T2)
    pr = [math.comb(n, i) * q**i * (1 - q)**(n - i) for i in range(n + 1)]
    return min(1.0, sum(x for x in pr if x <= pr[k1] * (1 + 1e-9)))
print('== R4 (raport)')
for c in ('para', 'ortho'):
    a = PN['sum'][c]; b = M39['sum'][c]; q = P39['sum'][c]
    print('  sonda new Ps %-5s %2d/16 ekspozycja %.5g tau %s orb | mumu 1439 %d/16 per bieg %d/16 p=%.3g | Ps 1439 (petla) %d/16 tau %s' % (
        c, a['k'], a['T'], a['tau'], b['k'], sum(PN['ev'][(i, c)]['entry'] == M39['ev'][(i, c)]['entry'] for i in range(16)), ptest(a['k'], a['T'], b['k'], b['T']), q['k'], q['tau']))
p, o = PN['sum']['para'], PN['sum']['ortho']
if p['k'] and o['k']:
    r = float(o['tau']) / float(p['tau']); print('  sonda new Ps tau_o/tau_p %.6g (pomiar 1135,0 -> model/pomiar %.4g; petla 1439: 204631)' % (r, r / 1135.0))
def taus(fn):
    t = [l for l in open(fn) if 'tau (MLE = mean t)' in l]
    return [re.search(r'tau \(MLE = mean t\) (\S+ \+/- \S+ \w+)', l).group(1) for l in t]
for v in ('old', 'new', 'new_leg'):
    fn = OUT + '/%s_6.txt' % v
    if os.path.exists(fn):
        t = taus(fn); print('  eksp. 6 %-7s p-Ps tau %s | o-Ps tau %s   (pomiar 125,14 ps / 142,04 ns)' % (v, t[0] if t else '?', t[1] if len(t) > 1 else '?'))
for t in ('1', '2', 'L2', '5Ps', '6', '7Ps'):
    a = open(OUT + '/old_%s.txt' % t).read().split('\n'); b = open(OUT + '/new_%s.txt' % t).read().split('\n')
    d = [x for x in difflib.unified_diff(a, b, lineterm='', n=0) if x[:1] in '+-' and x[:3] not in ('+++', '---')]
    print('  %s: linii roznych %d' % (t, len(d)))
    for x in d[:16]: print('      ' + x[:170])
v = OUT + '/validation1444.txt'
if os.path.exists(v):
    t = open(v).read(); print('R5:', 'TAK' if ('validation verdict: PASS' in t and 'EXIT 0' in t) else 'NIE')
else: print('R5: czeka na walidacje autora')
