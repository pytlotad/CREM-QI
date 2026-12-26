# Audit 1341 (offline): phase lag D = arg psi(r) - phi of the form-P guidance in track 1116, from the PHD columns of the archived runs
# 1335 (L95, G80 ... G160), 1337 / 1338 (L95 at other U0), 1340 (G240 ... G260, G140 ... G160 _u10).  Columns (PHD 1, audit 919): thps = arg of the
# cycle mean of psi(r) e^{-i phi} / |psi| (= cycle-mean phase lag D), cps = its modulus, Nps / Nch = cycle integrals of the psi / chi torques.
# J = J_tot + Lcm (dtheta-2pi) / 2 pi (as ana1335).  Rules H1341c, H1341n, H1341b, H1341s, H1341t (prereg1341.txt).
# python3 -B ana1341.py -> out/ana1341.txt.  ENV (code test only): SRC1341 = dir with the files (sub-dirs 1335 ...), NOWRITE.
import os, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []; U = os.environ.get('SRC1341', '/tmp/claude-1000/s/069245006898/scratchpad/u1341')
def P(t): OUT.append(t); print(t, flush=True)
CH = ('H_F0', 'H_F1', 'Ps_o', 'Ps_p'); U0B = {'H_F0': 2e-7, 'H_F1': 2e-7, 'Ps_o': 4e-6, 'Ps_p': 4e-6}
TAR = {1335: lambda fn: 'runs1335_H.tar.xz' if '_H_' in fn else 'runs1335_Ps.tar.xz', 1337: lambda fn: 'runs1337.tar.xz',
       1338: lambda fn: 'runs1338.tar.xz', 1340: lambda fn: 'runs1340.tar.xz'}
FILES = {(1335, f'L95_{c}.txt') for c in CH} | {(1335, f'G{g}_{c}.txt') for g in (80, 90, 140, 150, 155, 160) for c in CH}
FILES |= {(1340, f'G{g}_{c}.txt') for g in (240, 250, 255, 260) for c in CH} | {(1340, f'G{g}_{c}_u10.txt') for g in (140, 150, 155, 160) for c in CH[:2]}
FILES |= {(1337, f'L95_{c}_{u}.txt') for c in CH[2:] for u in ('u2', 'u8')} | {(1338, f'L95_{c}_{u}.txt') for c in CH[:2] for u in ('u5', 'u10')}
def path(sec_, fn): return os.path.join(U, str(sec_), fn)
if 'SRC1341' not in os.environ:
    need = {}
    for sec_, fn in FILES: need.setdefault((sec_, TAR[sec_](fn)), []).append(fn)
    for (sec_, tarn), fns in sorted(need.items()):
        if all(os.path.exists(path(sec_, f)) for f in fns): continue
        os.makedirs(os.path.join(U, str(sec_)), exist_ok=True)
        with tarfile.open(os.path.join(DD, '..', f'section-{sec_}', 'runs', tarn)) as tf:
            ms = [m for m in tf.getmembers() if os.path.basename(m.name) in fns]
            for m in ms: m.name = os.path.basename(m.name)
            tf.extractall(os.path.join(U, str(sec_)), members=ms, filter='data')
def load(sec_, fn):
    ls = open(path(sec_, fn)).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = {h: a[:, i] for i, h in enumerate(hd)}
    c['J'] = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); c['Tc'] = np.diff(np.concatenate(([0.0], c['t']))); return c
E = np.round(np.arange(0.955, 0.9951, 0.005), 3); JM = (E[:-1] + E[1:]) / 2
def model(J, a): x = np.abs(1 / np.tan(math.pi * (J - np.round(J)))); return x / np.sqrt(a * a + x * x)   # pass sum: |sin D| = |cot pi d| / sqrt(a^2 + cot^2)
P('== L95 (wychwyt 0,95 -> 1): |sin D| w przedzialach J 0,955 - 0,995; cps; udzial momentu psi; tempo z momentow / U0')
okc = okn = okt = True; S = {}
for ch in CH:
    c = load(1335, f'L95_{ch}.txt'); s = np.sin(c['thps']); u0 = U0B[ch]
    b = [(c['J'] >= E[i]) & (c['J'] < E[i + 1]) for i in range(8)]; ab = np.array([np.mean(np.abs(s[m])) for m in b]); S[ch] = float(np.sign(np.mean(s[b[-1]])))
    cmin = float(np.min(c['cps'][c['J'] >= E[0]])); okc &= cmin >= .9
    sh = np.array([np.sum(c['Nps'][m]) / np.sum(c['Nps'][m] + c['Nch'][m]) for m in b]); tq = np.array([np.sum(c['Nps'][m] + c['Nch'][m]) / np.sum(c['Tc'][m]) / u0 for m in b])
    gs = np.arange(0.0, 60.0, 0.001); err = [np.max(np.abs(model(JM, g) - ab)) for g in gs]; ia = int(np.argmin(err)); okt &= err[ia] <= .03; okn &= ab[-1] >= .95
    P(f'  {ch} U0 {u0:.0e}: |sin D| ' + ' '.join(f'{x:.4f}' for x in ab) + f'; cps min {cmin:.4f}; znak sin D {S[ch]:+.0f}; cos D srednio {np.mean(np.cos(c["thps"][c["J"] >= E[0]])):+.4f}')
    P('    udzial psi w momencie (Nps / (Nps + Nch)): ' + ' '.join(f'{x:.3f}' for x in sh)); P('    moment / (Tc U0): ' + ' '.join(f'{x:+.4f}' for x in tq))
    P(f'    H1341n {ch}: {"TAK" if ab[-1] >= .95 else "NIE"} (|sin D| przy J 0,990 - 0,995 {ab[-1]:.4f}; prog 0,95)')
    P(f'    H1341t {ch}: {"TAK" if err[ia] <= .03 else "NIE"} (suma przejsc: a = {gs[ia]:.3f}, max |model - pomiar| {err[ia]:.4f}; prog 0,03); model ' + ' '.join(f'{x:.4f}' for x in model(JM, gs[ia])))
P(f'  J_mid: ' + ' '.join(f'{x:.4f}' for x in JM))
P('== G (starty kolowe, cykle t >= 5e3): srednie sin D, |sin D|, cos D, cps min')
G = {}
for sec_, g, ch, suf in [(1335, g, ch, '') for g in (80, 90, 140, 150, 155, 160) for ch in CH] + [(1340, g, ch, '') for g in (240, 250, 255, 260) for ch in CH] + [(1340, g, ch, '_u10') for g in (140, 150, 155, 160) for ch in CH[:2]]:
    c = load(sec_, f'G{g}_{ch}{suf}.txt'); m = c['t'] >= 5e3; s = np.sin(c['thps'][m]); G[g, ch, suf] = (float(np.mean(s)), float(np.mean(np.abs(s))))
    cmin = float(np.min(c['cps'][m])); okc &= cmin >= .9
    P(f'  G{g}_{ch}{suf}: J {np.mean(c["J"][m]):.4f}; sin D {np.mean(s):+.4f}, |sin D| {np.mean(np.abs(s)):.4f}, cos D {np.mean(np.cos(c["thps"][m])):+.4f}; cps min {cmin:.4f}; udzial psi {np.sum(c["Nps"][m]) / np.sum(c["Nps"][m] + c["Nch"][m]):+.3f}')
P(f'H1341c (jakosc fazy cyklu, cps >= 0,9): {"TAK" if okc else "NIE"}')
P(f'H1341n (GLOWNA 1, |sin D| -> 1 przy poziomie): {"TAK" if okn else "NIE"}')
okb = True
for g, ch, suf in [(150, c, '') for c in CH] + [(250, c, '') for c in CH] + [(150, c, '_u10') for c in CH[:2]]:
    v = G[g, ch, suf][1]; okb &= v <= .1; P(f'  H1341b G{g}_{ch}{suf}: {"TAK" if v <= .1 else "NIE"} (|sin D| {v:.4f}; prog 0,1)')
P(f'H1341b (GLOWNA 2, sin D -> 0 na granicy J_b): {"TAK" if okb else "NIE"}')
oks = True
for ch in CH:
    pairs = [('L95 / G140', S[ch], G[140, ch, ''][0]), ('G90 / G140', G[90, ch, ''][0], G[140, ch, ''][0]), ('G140 / G160', G[140, ch, ''][0], G[160, ch, ''][0]),
             ('G240 / G260', G[240, ch, ''][0], G[260, ch, ''][0]), ('L95 / G90 (ta sama strona)', S[ch], -G[90, ch, ''][0])]
    ok = all(x * y < 0 for _, x, y in pairs); oks &= ok
    P(f'  H1341s {ch}: {"TAK" if ok else "NIE"} (' + '; '.join(f'{n} {x:+.3f} {y:+.3f}' for n, x, y in pairs) + ')')
P(f'H1341s (znak sin D zmienia sie na poziomie i na granicy): {"TAK" if oks else "NIE"}')
P(f'H1341t (ksztalt z sumy przejsc, przewidywanie niepewne): {"TAK" if okt else "NIE"}')
P('== raport: L95 przy innych U0 (1337, 1338): |sin D| w przedzialach')
for sec_, ch, u, u0 in [(1337, 'Ps_o', 'u2', 2e-6), (1337, 'Ps_o', 'u8', 8e-6), (1337, 'Ps_p', 'u2', 2e-6), (1337, 'Ps_p', 'u8', 8e-6), (1338, 'H_F0', 'u5', 5e-7), (1338, 'H_F0', 'u10', 1e-6), (1338, 'H_F1', 'u5', 5e-7), (1338, 'H_F1', 'u10', 1e-6)]:
    c = load(sec_, f'L95_{ch}_{u}.txt'); s = np.abs(np.sin(c['thps']))
    P(f'  {ch} U0 {u0:.0e}: ' + ' '.join(f'{np.mean(s[(c["J"] >= E[i]) & (c["J"] < E[i + 1])]):.4f}' for i in range(8)))
P('kanaly: wodor F = 0 (MS1 -1/2), F = 1 (+1/2); Ps o-Ps (+1/2, +1/2), p-Ps (+1/2, -1/2) -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1341.txt'), 'w').write('\n'.join(OUT) + '\n')
