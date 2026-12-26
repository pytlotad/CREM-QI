# Audit 1376: random initial phase (PHI0) and initial mean anomaly (MA0) in local1376 -- U(1) covariance and uniformity of the locked phases.
# Rules G1-G3 (prereg1376.txt).  python3 -B ana1376.py -> out/ana1376.txt.  ENV: RUNS1376 (dir or .tar.xz), NOWRITE.
import os, re, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def members(src):
    if os.path.isdir(src):
        for n in sorted(os.listdir(src)):
            if n.endswith('.txt'): yield n, open(os.path.join(src, n)).read().splitlines()
    else:
        with tarfile.open(src) as tf:
            for m in sorted(tf.getmembers(), key=lambda m: m.name):
                if m.name.endswith('.txt'): yield os.path.basename(m.name), tf.extractfile(m).read().decode().splitlines()
def cmean(x): return float(np.mod(np.angle(np.mean(np.exp(2j * np.pi * np.asarray(x)))) / (2 * np.pi), 1))   # circular mean, turns
def cdist(a, b): return float(abs(np.mod(a - b + .5, 1) - .5))                                                 # circular distance, turns
def ksp(x):   # KS against uniform on [0, 1): statistic and asymptotic p (Stephens small-n correction)
    x = np.sort(np.asarray(x)); n = len(x); i = np.arange(1, n + 1) / n; D = float(max(np.max(i - x), np.max(x - (i - 1 / n))))
    lam = (math.sqrt(n) + .12 + .11 / math.sqrt(n)) * D; p = 2 * sum((-1) ** (k - 1) * math.exp(-2 * k * k * lam * lam) for k in range(1, 101))
    return D, float(min(max(p, 0.0), 1.0))
def rayl(x): return float(abs(np.mean(np.exp(2j * np.pi * np.asarray(x)))))
RES = {}; src = os.environ.get('RUNS1376', os.path.join(DD, 'out', 'runs')); und = False
for n, ls in members(src):
    m = re.match(r'(H_F0|H_F1|Ps_o|Ps_p)_(B|P\d|M\d\d)\.txt$', n)
    if not m: continue
    ch, tag = m.group(1), m.group(2); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    h76 = [l for l in ls if l.startswith('# 1376 ')]; phi0 = float(h76[0].split()[3]) if h76 else 0.0; ma0 = float(h76[0].split()[5]) if h76 else 0.0
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = lambda h: a[:, hd.index(h)]
    J = c('J_tot') + c('Lcm') * c('dtheta-2pi') / (2 * math.pi); cap = np.abs(J - 1) < .005; ic = int(np.argmax(cap)) if cap.any() else -1
    N = len(a); W = 1000 if ch.startswith('H') else 300; k0 = N - W; ok = ic >= 0 and k0 >= ic + 50 and not any(l.startswith('# STOP') for l in ls)
    if not ok: und = True
    s = dict(tag=tag, phi0=phi0, ma0=ma0, N=N, ic=ic, ok=ok, L=float(np.mean(c('L')[k0:])), J=float(np.mean(J[k0:])), Lk=c('L'), Jk=J,
             uD=cmean(c('thps')[k0:] / (2 * math.pi)), vD=cmean(c('thch')[k0:] / (2 * math.pi)), cps=float(np.mean(c('cps')[k0:])), cch=float(np.mean(c('cch')[k0:])),
             w=float(np.mod(c('phr')[-1] / (2 * math.pi), 1)), wabs=float(c('phr')[-1]), dpr=float(np.mean(c('dpr')[k0:])), dps=float(np.mean(c('dps')[k0:])),
             ua=float(np.mod(np.sum(c('dps')), 1)), sdu=float(np.std(np.unwrap(c('thps')[k0:])) / (2 * math.pi)))
    RES.setdefault(ch, {})[tag] = s
    P(f'  {n:13s} PHI0 {phi0:.4f} MA0 {ma0:.4f} cykle {N} wychwyt {ic} ok {ok}; okno {W}: L {s["L"]:.5f} J {s["J"]:.5f} uD {s["uD"]:.4f} (sd {s["sdu"]:.4f}) vD {s["vD"]:.4f} '
      f'cps {s["cps"]:.3f} cch {s["cch"]:.3f} w {s["w"]:.4f} dps {s["dps"]:.5f} dpr {s["dpr"]:+.5f} ua(1374) {s["ua"]:.4f}')
full = all(ch in RES and 'B' in RES[ch] and sum(t.startswith('P') for t in RES[ch]) == 3 and sum(t.startswith('M') for t in RES[ch]) == (8 if ch.startswith('H') else 16)
           for ch in ('H_F0', 'H_F1', 'Ps_o', 'Ps_p')) and not und
nr = '' if full else ' (NIEROZSTRZYGNIETA)'; g1 = g2 = g3 = full
for ch in ('H_F0', 'H_F1', 'Ps_o', 'Ps_p'):
    if ch not in RES or 'B' not in RES[ch]: continue
    b = RES[ch]['B']
    for t in sorted(k for k in RES[ch] if k.startswith('P')):
        s = RES[ch][t]; m = min(len(s['Lk']), len(b['Lk'])); dLk = float(np.max(np.abs(s['Lk'][:m] - b['Lk'][:m]))); dJk = float(np.max(np.abs(s['Jk'][:m] - b['Jk'][:m])))
        dw = cdist(s['w'] - s['phi0'] / (2 * math.pi), b['w']); tw = 1e-3 + 1e-6 * abs(s['wabs']) / (2 * math.pi)
        ok1 = abs(s['N'] - b['N']) <= 1 and abs(s['L'] - b['L']) <= 1e-4 and abs(s['J'] - b['J']) <= 1e-4 and cdist(s['uD'], b['uD']) <= 1e-3 and cdist(s['vD'], b['vD']) <= 1e-3 and dw <= tw
        g1 &= ok1
        P(f'G1 {ch} {t} vs B: dN {s["N"] - b["N"]} dL {s["L"] - b["L"]:+.2e} dJ {s["J"] - b["J"]:+.2e} duD {cdist(s["uD"], b["uD"]):.2e} dvD {cdist(s["vD"], b["vD"]):.2e} '
          f'd(w - PHI0/2pi) {dw:.2e} (tol {tw:.1e}); po cyklach max|dL| {dLk:.2e} max|dJ| {dJk:.2e} -> {"tak" if ok1 else "nie"}')
    ms = [RES[ch][k] for k in sorted(RES[ch]) if k.startswith('M')]
    if not ms: continue
    uD = [s['uD'] for s in ms]; vD = [s['vD'] for s in ms]; w = [s['w'] for s in ms]; ua = [s['ua'] for s in ms]
    (Du, pu), (Dv, pv), (Dw, pw), (Da, pa) = ksp(uD), ksp(vD), ksp(w), ksp(ua)
    g2 &= pu >= .05; g3 &= pw >= .05
    P(f'zespol MA0 {ch} (n {len(ms)}): uD KS {Du:.3f} p {pu:.3f} R {rayl(uD):.3f} srednia {cmean(uD):.4f} | vD KS {Dv:.3f} p {pv:.3f} R {rayl(vD):.3f} | w KS {Dw:.3f} p {pw:.3f} R {rayl(w):.3f} '
      f'| ua(1374) KS {Da:.3f} p {pa:.3f}; L {min(s["L"] for s in ms):.5f}..{max(s["L"] for s in ms):.5f}; wychwyt {min(s["ic"] for s in ms)}..{max(s["ic"] for s in ms)}; '
      f'cps {min(s["cps"] for s in ms):.3f}..{max(s["cps"] for s in ms):.3f}; dpr {min(s["dpr"] for s in ms):+.4f}..{max(s["dpr"] for s in ms):+.4f}')
P(f'G1: {"TAK" if g1 else "NIE"}{nr} (PHI0 przesuwa tylko faze bezwzgledna: N, L, J, uD, vD jak w B, w przesuniete o PHI0 / 2pi; kazdy kanal)')
P(f'G2 (GLOWNA): {"TAK" if g2 else "NIE"}{nr} (zablokowana faza wzgledna uD = arg <psi e^-i phi> / 2pi jednostajna w zespole MA0: KS p >= 0,05 w kazdym kanale)')
P(f'G3: {"TAK" if g3 else "NIE"}{nr} (bezwzgledna faza zegara chi w = phr / 2pi mod 1 na koncu jednostajna w zespole MA0: KS p >= 0,05 w kazdym kanale)')
P('kanaly: wodor F = 0, F = 1; Ps o-Ps, p-Ps -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1376.txt'), 'w').write('\n'.join(OUT) + '\n')
