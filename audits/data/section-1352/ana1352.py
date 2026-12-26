# Audit 1352: start dependence of the capture factor R = U0 (t_cap - t0) / ln(J_cap / J0) (1351) in track 1116, local1325 unchanged, empty field.
# New runs S85 / S97 / S98 (runs/jobs1352.py), 4 channels.  Reference R95 per channel = 1351 values at the same U0 (fixed in prereg1352.txt).
# Rules H1352u (map shape), H1352c (constant R).  Print-only: map R and decomposition of R by thirds of the ln J path (map and runs; also the
# archived 1335 G90 Ps and 1338 u10 / 1335 L95 Ps runs).  python3 -B ana1352.py -> out/ana1352.txt.  ENV: RUNS1352 (dir or .tar.xz), NOWRITE.
import os, re, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
R95 = {'H_F0': 1.1196, 'H_F1': 1.1196, 'Ps_o': 1.1189, 'Ps_p': 1.1190}
MU = {'H': 1 / (1 + 1 / 1836.15267343), 'Ps': 0.5}; U = {'H': 1e-6, 'Ps': 4e-6}
def mapsteps(mu, U0, J0, tmax_u=1.0):   # = runmap of ../section-1345/map1345.py with Nold = 0, D0 = 0, recording (J, U0 dt) per pass
    W = 0.5 / mu; J, t, k = J0, 0.0, 0; S = 0j; st = []
    while t * U0 < tmax_u:
        T = 2 * math.pi * J ** 3 / mu; D = math.atan2(S.imag, S.real) if abs(S) > 0 else 0.0
        if k == 0: D = 0.0
        w = math.exp(-(J * W / (J * J / mu)) ** 2 / 2); Jn = J + U0 * T * J * math.sin(D); e = complex(math.cos(-2 * math.pi * Jn), math.sin(-2 * math.pi * Jn))
        S = S * e + w * e; st.append((J, U0 * T)); t += T; J = Jn; k += 1
        if abs(J - 1) < .005: return np.array(st), J
    return np.array(st), float('nan')
def thirds(Js, du, J0, Jc):   # local R in each third of the ln J path: (sum U0 dt in third) / (ln-length of third)
    L = math.log(Jc / J0); f = np.log(Js / J0) / L; r = []
    for a, b in ((-1e9, 1 / 3), (1 / 3, 2 / 3), (2 / 3, 1e9)): r.append(du[(f >= a) & (f < b)].sum() / (L / 3))
    return r
def readrun(ls):
    hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; u0 = -float(re.search(r' KAPPA (\S+)', [l for l in ls if l.startswith('# 871 ')][0]).group(1))
    ix = [hd.index(h) for h in ('t', 'J_tot', 'Lcm', 'dtheta-2pi')]
    a = np.array([[float(l.split()[i]) for i in ix] for l in ls if l and l[0].isdigit()]); t = a[:, 0]; J = a[:, 1] + a[:, 2] * a[:, 3] / (2 * math.pi)
    cap = np.abs(J - 1) < .005; ic = int(np.argmax(cap)) if cap.any() else -1
    return u0, t, J, ic
def runstats(u0, t, J, ic):
    if ic < 0: return None
    R = u0 * (t[ic] - t[0]) / math.log(J[ic] / J[0]); th = thirds(J[:ic], u0 * np.diff(t[:ic + 1]), J[0], J[ic]); return R, th, J[0], J[ic]
def members(src):
    if os.path.isdir(src):
        for n in sorted(os.listdir(src)):
            if n.endswith('.txt'): yield n, open(os.path.join(src, n)).read().splitlines()
    else:
        with tarfile.open(src) as tf:
            for m in tf.getmembers():
                if m.name.endswith('.txt'): yield os.path.basename(m.name), tf.extractfile(m).read().decode().splitlines()
P('== mapa 1342 (teoria, nie odniesienie): R i R lokalne w tercjach drogi ln J')
MAP = {}
for sp in ('H', 'Ps'):
    for J0 in (0.85, 0.90, 0.95, 0.97, 0.98):
        st, Jc = mapsteps(MU[sp], U[sp], J0); R = st[:, 1].sum() / math.log(Jc / J0); MAP[(sp, J0)] = R
        P(f'  {sp:2s} J0 {J0:.2f}: R {R:.4f}; tercje ' + ' '.join(f'{x:.4f}' for x in thirds(st[:, 0], st[:, 1], J0, Jc)))
src = os.environ.get('RUNS1352', os.path.join(DD, 'out', 'runs')); RES = {}
P(f'== biegi 1352 ({os.path.basename(src)})')
for n, ls in members(src):
    m = re.match(r'S(\d+)_(H_F0|H_F1|Ps_o|Ps_p)\.txt$', n)
    if not m: continue
    g, ch = int(m.group(1)), m.group(2); s = runstats(*readrun(ls)); RES[(ch, g)] = s
    if s is None: P(f'  {n:14s} bez wychwytu w biegu'); continue
    R, th, J0, Jc = s; mp = MAP[(ch[:2].rstrip('_'), g / 100)]
    P(f'  {n:14s} J0 {J0:.4f} J_cap {Jc:.5f}: R {R:.4f}, R - R95 {R - R95[ch]:+.4f}; mapa {mp:.4f} (R/mapa - 1 {R / mp - 1:+.4f}); tercje ' + ' '.join(f'{x:.4f}' for x in th))
P('== archiwa (tylko wydruk): tercje w biegach 1335 G90 / L95 Ps i 1338 u10 H')
for tp, pat in (('../section-1335/runs/runs1335_Ps.tar.xz', r'(G90|L95)_Ps_[op]\.txt$'), ('../section-1338/runs/runs1338.tar.xz', r'L95_H_F[01]_u10\.txt$')):
    for n, ls in members(os.path.join(DD, tp)):
        if re.search(pat, n):
            s = runstats(*readrun(ls)); P(f'  {n:18s} J0 {s[2]:.4f}: R {s[0]:.4f}; tercje ' + ' '.join(f'{x:.4f}' for x in s[1]))
oku = okc = True; full = True
P('== reguly (kazdy kanal osobno)')
for ch in ('H_F0', 'H_F1', 'Ps_o', 'Ps_p'):
    r = [RES.get((ch, g)) for g in (85, 97, 98)]
    if any(x is None for x in r): full = False; P(f'  {ch}: brak wychwytu w ktoryms biegu -> reguly nierozstrzygniete'); continue
    d = [x[0] - R95[ch] for x in r]; u = d[0] >= 0.0175 and d[2] >= 0.009; c = max(abs(x) for x in d) <= 0.005; oku &= u; okc &= c
    P(f'  {ch}: R - R95 przy 0,85 / 0,97 / 0,98: ' + ' / '.join(f'{x:+.4f}' for x in d) + f'; ksztalt mapy {"TAK" if u else "NIE"}; staly {"TAK" if c else "NIE"}')
P(f'H1352u: {"TAK" if (oku and full) else ("NIEROZSTRZYGNIETA" if not full else "NIE")} (R(0,85) - R95 >= 0,0175 i R(0,98) - R95 >= 0,009 w kazdym kanale)')
P(f'H1352c (GLOWNA): {"TAK" if (okc and full) else ("NIEROZSTRZYGNIETA" if not full else "NIE")} (|R - R95| <= 0,005 przy 0,85, 0,97 i 0,98 w kazdym kanale)')
P('kanaly: wodor F = 0, F = 1; Ps o-Ps, p-Ps -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1352.txt'), 'w').write('\n'.join(OUT) + '\n')
