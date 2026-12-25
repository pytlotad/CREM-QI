# Audit 1328: steps per pass across beam energies; rules K1, K2, H1328 (main).  python3 -B ana1328.py -> out/ana1328.txt
import os, re, collections
H = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(H, 'out', 'runs'); P27 = os.path.join(H, '..', 'section-1327', 'out', 'runs')
OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def rd(d, f): return open(os.path.join(d, f)).read()
def ms(d, f, strip=None):
    ls = [l for l in rd(d, f).splitlines() if l]
    if strip: ls = [re.sub(strip, '', l) for l in ls]
    return collections.Counter(ls)
def same(a, b, da, db, steps):
    r = dict(rc=rd(da, 'rc.txt') == rd(db, 'rc.txt'), summary=rd(da, 'summary.txt') == rd(db, 'summary.txt'),
             err=rd(da, 'err.txt') == rd(db, 'err.txt'), capdump=ms(da, 'capdump.txt') == ms(db, 'capdump.txt'))
    if steps: r['steps'] = ms(da, 'steps.txt', r' wall=\S+') == ms(db, 'steps.txt', r' wall=\S+')
    else: r['nosteps'] = rd(da, 'steps.txt') == ''
    P(f'  {a} vs {b}: ' + ', '.join(f'{k} {"=" if v else "ROZNE"}' for k, v in r.items())); return all(r.values())
def parse(d):
    out = []
    for l in rd(d, 'steps.txt').splitlines():
        f = dict(x.split('=', 1) for x in l.split()[2:]); f['pass'] = l.split()[1]; out.append(f)
    return out
P('== K1 (domyslnie) wobec 1327 K1'); k1 = same('K1', '1327 K1', os.path.join(O, 'K1'), os.path.join(P27, 'K1'), False)
P('== K2 (N 1600 bez WALLCLOCK) wobec 1327 S1'); k2 = same('K2', '1327 S1', os.path.join(O, 'K2'), os.path.join(P27, 'S1'), True)
LIST = (1600, 2000, 4000, 10000)
fin, fuse = [], []
for t, src in (('1327 C1 (X, 0,6 eV)', os.path.join(P27, 'C1')), ('1327 DS1 (D, N 1600)', os.path.join(P27, 'DS1'))):
    for f in parse(src):
        if f['gate'] == '0': fin.append(int(f['steps']))
P(f'== 1327: przebiegi zakonczone {len(fin)}, max krokow {max(fin)}')
for K in ('3', '0.6', '0.1', '0.01', '0.001', '0.0001'):
    d = os.path.join(O, 'E_' + K); ps = parse(d); st = sorted(int(f['steps']) for f in ps if f['gate'] == '0')
    g2 = [f for f in ps if f['gate'] == '2']; W = sum(float(f['wall']) for f in ps); S = sum(int(f['steps']) for f in ps)
    oc = collections.Counter(f['out'] for f in ps); fin += st; fuse += [(K, int(f['steps']), f['pass'], f['out']) for f in g2]
    q = (lambda p: st[min(len(st) - 1, int(p * len(st)))] if st else 0)
    sm = [l for l in rd(d, 'summary.txt').splitlines() if 'sigma_capture' in l]
    P(f'== K {K} eV: rc {rd(d, "rc.txt").strip()}, przebiegi {len(ps)} (pass2 {sum(f["pass"] == "pass2" for f in ps)}), zakonczone {len(st)}, bezpiecznik (gate=2) {len(g2)}; '
      f'kroki mediana {q(0.5)}, 90 % {q(0.9)}, max {st[-1] if st else 0}; {S / W if W else 0:.1f} krokow/s; max wall {max((float(f["wall"]) for f in ps), default=0):.1f} s')
    P('   wyniki przebiegow: ' + ', '.join(f'{k} {v}' for k, v in sorted(oc.items())))
    P('   zakonczone > ' + ', '.join(f'{n}: {sum(s > n for s in st)}' for n in LIST))
    for f in g2: P(f'   bezpiecznik: {f["pass"]} b={f["b"]} steps={f["steps"]} t={f["t"]}')
    P('   ' + (sm[0][:160] if sm else '(brak linii sigma_capture)'))
NR = next((n for n in LIST if n >= max(fin)), None)
P(f'== N_rec = najmniejsze z {LIST} >= max krokow zakonczonych ({max(fin)}): {NR}')
bad = [x for x in fuse if NR is None or x[1] < NR]
P(f'   przebiegi z bezpiecznikiem przed N_rec: {len(bad)} ' + str(bad[:10]))
hm = NR is not None and not bad
P(f'K1: {"TAK" if k1 else "NIE"}'); P(f'K2: {"TAK" if k2 else "NIE"}'); P(f'H1328 (GLOWNA): {"TAK" if hm else "NIE"}')
open(os.path.join(H, 'out', 'ana1328.txt'), 'w').write('\n'.join(OUT) + '\n')
