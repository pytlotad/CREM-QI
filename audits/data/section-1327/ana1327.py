# Audit 1327: rules K1, K2, H1327 (main), report R.  Usage: python3 -B ana1327.py  -> out/ana1327.txt
import os, re, collections, hashlib
H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, 'out', 'runs'); P23 = os.path.join(H, '..', 'section-1323', 'out', 'runs')
OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def rd(d, f): return open(os.path.join(d, f)).read()
def ms(d, f, strip=None):
    ls = [l for l in rd(d, f).splitlines() if l]
    if strip: ls = [re.sub(strip, '', l) for l in ls]
    return collections.Counter(ls)
def h(s): return hashlib.sha256(s.encode()).hexdigest()[:10]
def same(a, b, da, db):
    r = dict(rc=rd(da, 'rc.txt') == rd(db, 'rc.txt'), summary=rd(da, 'summary.txt') == rd(db, 'summary.txt'),
             err=rd(da, 'err.txt') == rd(db, 'err.txt'), capdump=ms(da, 'capdump.txt') == ms(db, 'capdump.txt'))
    if os.path.exists(os.path.join(da, 'steps.txt')) and os.path.exists(os.path.join(db, 'steps.txt')):
        r['steps'] = ms(da, 'steps.txt', r' wall=\S+') == ms(db, 'steps.txt', r' wall=\S+')
    P(f'  {a} vs {b}: ' + ', '.join(f'{k} {"=" if v else "ROZNE"}' for k, v in r.items())); return all(r.values())
def line(d):
    s = [l for l in rd(d, 'summary.txt').splitlines() if 'sigma_capture' in l]; return s[0][:150] if s else '(brak linii sigma_capture)'
runs = {t: os.path.join(O, t) for t in ('K1', 'C1', 'S1', 'S2', 'S3a', 'S3b', 'DS1', 'DS2')}
for t, d in runs.items(): P(f'{t}: rc {rd(d, "rc.txt").strip()} summary {h(rd(d, "summary.txt"))} err {h(rd(d, "err.txt"))} | {line(d)}')
P('== K1 (domyslnie, bez przelacznika) wobec 1323 D1'); k1 = same('K1', '1323 D1', runs['K1'], os.path.join(P23, 'D1'))
k1 = k1 and rd(runs['K1'], 'steps.txt') == ''
P('== K2 (C1, budzet 1e12 krokow) wobec 1323 W1 (200 s)'); k2 = same('C1', '1323 W1', runs['C1'], os.path.join(P23, 'W1'))
g = sum(' gate=1 ' in l for l in rd(runs['C1'], 'steps.txt').splitlines()); P(f'  C1 gate=1: {g}'); k2 = k2 and g == 0
N = int(open(os.path.join(H, 'out', 'runs', 'nstar.txt')).read())
st = [l for l in rd(runs['C1'], 'steps.txt').splitlines()]
S = sum(int(re.search(r'steps=(\d+)', l).group(1)) for l in st); W = sum(float(re.search(r'wall=(\S+)', l).group(1)) for l in st)
P(f'== Kalibracja C1: {len(st)} przebiegow, {S} krokow, {W:.1f} s, {S / W:.2f} krokow/s; N* = {N}')
for l in sorted(st, key=lambda l: -int(re.search(r'steps=(\d+)', l).group(1)))[:5]: P('  ' + l)
P('== H1327 (GLOWNA): biegi z N* identyczne (summary, err, rc bajtowo; CAPDUMP i STEP1327 bez wall jako zbiory)')
hx = [same('S1', t, runs['S1'], runs[t]) for t in ('S2', 'S3a', 'S3b')] + [same('DS1', 'DS2', runs['DS1'], runs['DS2'])]
hm = all(hx)
P('== Raport')
for t in ('S1', 'DS1'):
    sl = rd(runs[t], 'steps.txt').splitlines(); P(f'  {t}: przebiegi {len(sl)}, gate=1: {sum(" gate=1 " in l for l in sl)}')
    for l in sl:
        if ' gate=1 ' in l: P('    ' + l)
P(f'  S1 vs C1: ' + ('summary =' if rd(runs['S1'], 'summary.txt') == rd(runs['C1'], 'summary.txt') else 'summary ROZNE'))
P(f'  DS1 vs K1: ' + ('summary =' if rd(runs['DS1'], 'summary.txt') == rd(runs['K1'], 'summary.txt') else 'summary ROZNE'))
P(f'K1: {"TAK" if k1 else "NIE"}'); P(f'K2: {"TAK" if k2 else "NIE"}'); P(f'H1327 (GLOWNA): {"TAK" if hm else "NIE"}')
open(os.path.join(H, 'out', 'ana1327.txt'), 'w').write('\n'.join(OUT) + '\n')
