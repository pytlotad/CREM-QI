# Audit 1347: grid test of the residual g / (J cps) - 1 of 1346 (g = Nps / (Tc U0 sin thps), estimator of 1343).  Rules K1, H1347h, H1347p
# (prereg1347.txt).  Reference DX = W/5: L95_H_F{0,1}_u10 (1338 archive, U0 1e-6), L95_Ps_{o,p} (1335 archive, U0 4e-6), extracted to scratch u1347.
# python3 -B ana1347.py -> out/ana1347.txt.  ENV (code test only): RUNS1347, REF1347 (dirs), NOWRITE.
import os, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []; R = os.environ.get('RUNS1347', os.path.join(DD, 'out', 'runs')); U = os.environ.get('REF1347', '/tmp/claude-1000/s/069245006898/scratchpad/u1347')
def P(t): OUT.append(t); print(t, flush=True)
REFS = (('section-1338', 'runs1338.tar.xz', ('L95_H_F0_u10.txt', 'L95_H_F1_u10.txt')), ('section-1335', 'runs1335_Ps.tar.xz', ('L95_Ps_o.txt', 'L95_Ps_p.txt')))
if 'REF1347' not in os.environ:
    for sec, tarn, fns in REFS:
        if all(os.path.exists(os.path.join(U, f)) for f in fns): continue
        os.makedirs(U, exist_ok=True)
        with tarfile.open(os.path.join(DD, '..', sec, 'runs', tarn)) as tf:
            ms = [m for m in tf.getmembers() if os.path.basename(m.name) in fns]
            for m in ms: m.name = os.path.basename(m.name)
            tf.extractall(U, members=ms, filter='data')
def rows(fn): return [l for l in open(fn).read().splitlines() if l and l[0].isdigit()]
def load(fn):
    ls = open(fn).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = {h: a[:, i] for i, h in enumerate(hd)}
    c['J'] = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); c['Tc'] = np.diff(np.concatenate(([c['t'][0] - (c['t'][1] - c['t'][0])], c['t']))); return c
E = np.round(np.arange(0.955, 0.9951, 0.005), 3); JM = (E[:-1] + E[1:]) / 2
def stats(fn, u0):
    c = load(fn); J = c['J']; s = np.sin(c['thps']); gm = c['Nps'] / (c['Tc'] * u0 * s); b = [(J >= E[i]) & (J < E[i + 1]) for i in range(8)]
    cap = np.abs(J - 1) < .005; tu = c['t'][int(np.argmax(cap))] * u0 if cap.any() else float('nan')
    return dict(g=np.array([np.mean(gm[m] / J[m]) - 1 for m in b]), c=np.array([np.mean(c['cps'][m]) - 1 for m in b]),
                r=np.array([np.mean(gm[m] / (J[m] * c['cps'][m])) - 1 for m in b]), n=int(sum(m.sum() for m in b)), tu=tu)
k = rows(os.path.join(R, 'K_H_F0.txt')); a = [l for l in rows(os.path.join(U, 'L95_H_F0_u10.txt')) if float(l.split()[1]) <= 20000]
ok1 = len(k) == len(a) and all(x == y for x, y in zip(k, a)); P(f'K1: {"TAK" if ok1 else "NIE"} ({sum(x == y for x, y in zip(k, a))} / {len(a)} wierszy t <= 2e4 identycznych z archiwum 1338 L95_H_F0_u10; bieg K {len(k)})')
f = lambda v: ' '.join(f'{x:+.5f}' for x in v)
okh = okp = True; ST = {}
for ch, ref, u0, grids in (('H_F0', 'L95_H_F0_u10.txt', 1e-6, ('G75', 'G10')), ('H_F1', 'L95_H_F1_u10.txt', 1e-6, ('G75', 'G10')), ('Ps_o', 'L95_Ps_o.txt', 4e-6, ('G10',)), ('Ps_p', 'L95_Ps_p.txt', 4e-6, ('G10',))):
    st = {'G5': stats(os.path.join(U, ref), u0)}
    for g in grids: st[g] = stats(os.path.join(R, f'{g}_{ch}.txt'), u0)
    ST[ch] = st; P(f'== {ch} U0 {u0:.0e}')
    for g in ('G5',) + grids:
        x = st[g]; P(f'  DX = W/{ {"G5": 5, "G75": 7.5, "G10": 10}[g] }: cykli {x["n"]}; t U0 wychwytu {x["tu"]:.5f}')
        P(f'    g / J - 1:     {f(x["g"])}'); P(f'    cps - 1:       {f(x["c"])}'); P(f'    g / (J cps) - 1: {f(x["r"])}')
    r5 = float(np.max(np.abs(st['G5']['r']))); r10 = float(np.max(np.abs(st['G10']['r']))); ok = r10 <= 0.5 * r5
    if ch[0] == 'H':
        okh &= ok; r75 = float(np.max(np.abs(st['G75']['r'])))
        pexp = math.log(r5 / r10) / math.log(2) if r10 > 0 else float('nan')
        P(f'  H1347h {ch}: {"TAK" if ok else "NIE"} (max |reszta| W/5 {r5:.5f}, W/7,5 {r75:.5f}, W/10 {r10:.5f}; prog W/10 <= 0,5 x W/5; raport wykladnik log2(W/5 / W/10) {pexp:.2f})')
    else:
        okp &= ok; P(f'  H1347p {ch}: {"TAK" if ok else "NIE"} (max |reszta| W/5 {r5:.5f}, W/10 {r10:.5f}; prog 0,5 x)')
P('  J_mid: ' + ' '.join(f'{v:.4f}' for v in JM))
P(f'H1347h (GLOWNA, wodor): {"TAK" if okh else "NIE"}'); P(f'H1347p (Ps): {"TAK" if okp else "NIE"}')
P('kanaly: wodor F = 0, F = 1 (U0 1e-6); Ps o-Ps, p-Ps (U0 4e-6) -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1347.txt'), 'w').write('\n'.join(OUT) + '\n')
