# Audit 1439: W0 gate, W1 (main), W2, W3 reports.
import re, math
OUT = '/home/teddy/Projekty/CREM-QI/audits/data/section-1439/out'
O38 = '/home/teddy/Projekty/CREM-QI/audits/data/section-1438/out'
PAIRS = ['Ps', 'mumu', 'tt', 'pp', 'H', 'Mu', 'muH']
def load(t):
    d = {'ev': {}, 'sum': {}, 'sum4': {}}
    for l in open(OUT + '/' + t + '.txt'):
        f = l.split()
        if not f: continue
        if f[0] == 'pair': d['head'] = l.strip()
        if f[0] == 'EV':
            d['ev'][(int(f[2]), f[3])] = dict(valid=int(f[5]), entry=int(f[7]), exp=float(f[9]), w=float(f[11]), rmin=float(f[13]))
        if f[0] in ('SUM', 'SUM4'):
            k, n = f[3].split('/')
            d[f[0].lower()][f[1]] = dict(k=int(k), n=int(n), T=float(f[5]), rate=f[7], tau=f[9])
        if f[0] == 'WALL': d['wall'] = f[1]
    return d
D = {t: load(t) for t in PAIRS}
def old(t):
    s = open(O38 + '/new_7' + t + '.txt').read(); r = {}
    for c in ('para', 'ortho'):
        m = re.search(r'^  ' + c + r' ?: contact entries (\d+)/(\d+), entry rate (\S+) /orbit,.*?(?:tau = (\S+) orbits|$)', s, re.M)
        r[c] = (int(m.group(1)), int(m.group(2)), m.group(3), m.group(4))
    return r
print('== W0 (bramka): biegi 0-3 = 1438 new_7*')
W0 = True
for t in ('Ps', 'H', 'mumu', 'pp', 'tt'):
    o = old(t)
    for c in ('para', 'ortho'):
        s = D[t]['sum4'][c]; mine = (s['k'], s['n'], s['rate'], s['tau'] if s['k'] else None)
        ok = mine == o[c]; W0 &= ok
        print('  %-4s %-5s 1439 %s  1438 %s  %s' % (t, c, mine, o[c], 'SAME' if ok else 'DIFF'))
print('W0:', 'TAK' if W0 else 'NIE')
def ptest(k1, T1, k2, T2):
    n = k1 + k2; q = T1 / (T1 + T2)
    pr = [math.comb(n, i) * q**i * (1 - q)**(n - i) for i in range(n + 1)]
    return min(1.0, sum(x for x in pr if x <= pr[k1] * (1 + 1e-9)))
print('== W1 (GLOWNA): tempo wejsc vs Ps, dokladny test warunkowy Poissona')
W1 = True
for t in ('mumu', 'tt'):
    for c in ('para', 'ortho'):
        a = D['Ps']['sum'][c]; b = D[t]['sum'][c]
        p = ptest(b['k'], b['T'], a['k'], a['T']); W1 &= p >= 0.01
        print('  %-4s vs Ps %-5s  %d/%.4g orb vs %d/%.4g orb  rate %.4g vs %.4g  p = %.4g' % (t, c, b['k'], b['T'], a['k'], a['T'], b['k']/b['T'], a['k']/a['T'], p))
print('W1 (GLOWNA):', ('TAK' if W1 else 'NIE') + ('' if W0 else '  (W0 NIE: z zastrzezeniem, bez wniosku)'))
print('== W2 (raport): status wejscia per bieg jak Ps')
for t in ('mumu', 'tt', 'pp'):
    for c in ('para', 'ortho'):
        same = sum(D[t]['ev'][(i, c)]['entry'] == D['Ps']['ev'][(i, c)]['entry'] for i in range(16))
        diff = [i for i in range(16) if D[t]['ev'][(i, c)]['entry'] != D['Ps']['ev'][(i, c)]['entry']]
        print('  %-4s %-5s jak Ps %d/16  rozne biegi %s' % (t, c, same, diff))
def garwood(k, T):
    # 68.27 % central interval via chi2 quantiles by bisection on the Poisson cdf
    def cdf(k, m): return sum(math.exp(-m) * m**i / math.factorial(i) for i in range(k + 1))
    def solve(f, lo, hi):
        for _ in range(200):
            mid = (lo + hi) / 2
            if f(mid) > 0: lo = mid
            else: hi = mid
        return (lo + hi) / 2
    a = 0.1587
    lo = 0.0 if k == 0 else solve(lambda m: a - (1 - cdf(k - 1, m)), 0, 10 * k + 10)
    hi = solve(lambda m: cdf(k, m) - a, 0, 10 * k + 20)
    return lo / T, hi / T
print('== W3 (raport): wszystkie pary, osobno p / o (H, Mu, muH: p = F=0, o = F=1)')
for t in PAIRS:
    d = D[t]; print('  ' + d['head'] + '  WALL ' + d.get('wall', '?'))
    for c in ('para', 'ortho'):
        s = d['sum'][c]; lo, hi = garwood(s['k'], s['T'])
        rmin = sorted(d['ev'][(i, c)]['rmin'] for i in range(16))
        print('     %-5s wejscia %2d/%d ekspozycja %.5g orb tempo %s [68%%: %.4g, %.4g] tau %s orb  r_min/a mediana %.4g' % (c, s['k'], s['n'], s['T'], s['rate'], lo, hi, s['tau'], rmin[8]))
    p, o = d['sum']['para'], d['sum']['ortho']
    if p['k'] and o['k']:
        print('     tau_o/tau_p %.6g  geometria (tempo p / tempo o) %.6g' % (float(o['tau']) / float(p['tau']), (p['k']/p['T']) / (o['k']/o['T'])))
    if t == 'Ps' and p['k'] and o['k']:
        print('     Ps pomiar tau_o/tau_p = 1135,0 (142,04 ns / 125,14 ps); model / pomiar = %.4g' % (float(o['tau']) / float(p['tau']) / 1135.0))
