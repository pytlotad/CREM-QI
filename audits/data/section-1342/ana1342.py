# Audit 1342 (offline): the phase lag D = arg psi - phi of form-P guidance (track 1116) as a pass sum, without fitted parameters.
# Field at the particle = sum over earlier revolutions j < k of w_jk exp(-i (M_k - M_j)), M = source phase at mid-cycle (from the PHD column dps),
# w_jk = exp(-J_j^2 W^2 / 2 r_j^2) (phase gradient along pass j) x exp(-(r_k - r_j)^2 / 2 W^2) (radial overlap) x exp(-GAM (t_k - t_j)).
# The current revolution does not contribute: deposit delay TAUEX = 0.3 T0 puts its trail > 3 W away (chord 1.62 r).  D_pred = arg of the sum.
# A: archive-driven (dps, r = (rmin + rmax) / 2, t from the runs).  B: closed map (no archive input): J_0 = 0.95, empty field, dps = J,
#   r = J^2 / mu, T = 2 pi J^3 / mu, dJ = U0 T J sin D (moment = U0 |sin D| J, 1341 post hoc).  Rules H1342a, H1342b, H1342m, H1342f (prereg1342.txt).
# python3 -B ana1342.py -> out/ana1342.txt.  ENV (code test only): SRC1342 = dir with files, NOWRITE, MAPONLY.
import os, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []; U = os.environ.get('SRC1342', '/tmp/claude-1000/s/069245006898/scratchpad/u1342')
def P(t): OUT.append(t); print(t, flush=True)
CH = ('H_F0', 'H_F1', 'Ps_o', 'Ps_p'); U0B = {'H_F0': 2e-7, 'H_F1': 2e-7, 'Ps_o': 4e-6, 'Ps_p': 4e-6}
MU = {'H_F0': 1 / (1 + 1 / 1836.15267343), 'H_F1': 1 / (1 + 1 / 1836.15267343), 'Ps_o': 0.5, 'Ps_p': 0.5}
GAMC = {'H_F0': 7.559e-9, 'H_F1': 7.559e-9, 'Ps_o': 3.781558e-09, 'Ps_p': 3.781558e-09}
TAR = {1335: lambda fn: 'runs1335_H.tar.xz' if '_H_' in fn else 'runs1335_Ps.tar.xz', 1340: lambda fn: 'runs1340.tar.xz'}
FILES = {(1335, f'L95_{c}.txt') for c in CH} | {(1335, f'G150_{c}.txt') for c in CH} | {(1340, f'G250_{c}.txt') for c in CH} | {(1340, f'G150_{c}_u10.txt') for c in CH[:2]}
def path(sec_, fn): return os.path.join(U, str(sec_), fn)
if 'SRC1342' not in os.environ and not os.environ.get('MAPONLY'):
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
    c['J'] = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); return c
def wrap(x): return (x + math.pi) % (2 * math.pi) - math.pi
def passsum(dps, r, t, Jp, W, gam, kmax=None):
    # mid-cycle source phase M_k; pseudo-pass 0 (unprinted first revolution) = copy of pass 1, one period earlier
    dps = np.concatenate(([dps[0]], dps)); r = np.concatenate(([r[0]], r)); Jp = np.concatenate(([Jp[0]], Jp)); t = np.concatenate(([t[0] - (t[1] - t[0])], t))
    B = 2 * math.pi * np.cumsum(dps); M = B - math.pi * dps; lw = -(Jp * W / r) ** 2 / 2; n = len(dps) if kmax is None else min(len(dps), kmax + 1); D = np.full(n, np.nan)
    for k in range(1, n):
        w = np.exp(lw[:k] - (r[k] - r[:k]) ** 2 / (2 * W * W) - gam * (t[k] - t[:k])); D[k] = np.angle(np.sum(w * np.exp(-1j * (M[k] - M[:k]))))
    return D[1:]
E = np.round(np.arange(0.955, 0.9951, 0.005), 3); JM = (E[:-1] + E[1:]) / 2
R1339 = {'H_F0': None}
def model(J, a): x = np.abs(1 / np.tan(math.pi * (J - np.round(J)))); return x / np.sqrt(a * a + x * x)
def fita(ab): gs = np.arange(0.0, 60.0, 0.001); err = np.array([np.max(np.abs(model(JM, g) - ab)) for g in gs]); i = int(np.argmin(err)); return gs[i], err[i]
AMEAS = {'H_F0': 5.104, 'H_F1': 5.105, 'Ps_o': 5.059, 'Ps_p': 5.059}   # 1341
oka = okb = True
if not os.environ.get('MAPONLY'):
    P('== A: suma przejsc z historii faz biegow (dps, r, t z archiwum; bez parametrow)')
    for ch in CH:
        c = load(1335, f'L95_{ch}.txt'); W = 0.5 / MU[ch]; kk = int(np.argmax(c['J'] >= E[-1])) + 50 if (c['J'] >= E[-1]).any() else len(c['J'])
        Dp = passsum(c['dps'], (c['rmin'] + c['rmax']) / 2, c['t'], c['J'], W, GAMC[ch], kk); n = len(Dp); Dm = c['thps'][:n]; J = c['J'][:n]
        b = [(J >= E[i]) & (J < E[i + 1]) for i in range(8)]; am = np.array([np.mean(np.abs(np.sin(Dm[m]))) for m in b]); ap = np.array([np.mean(np.abs(np.sin(Dp[m]))) for m in b])
        inb = (J >= E[0]) & (J < E[-1]); med = float(np.median(np.abs(wrap(Dp[inb] - Dm[inb])))); dev = float(np.max(np.abs(ap - am))); ok = dev <= .02 and med <= .05; oka &= ok
        P(f'  {ch}: |sin D| pomiar ' + ' '.join(f'{x:.4f}' for x in am)); P(f'        |sin D| suma  ' + ' '.join(f'{x:.4f}' for x in ap))
        P(f'    H1341a {ch}: {"TAK" if ok else "NIE"} (max |roznica| w przedzialach {dev:.4f}, prog 0,02; mediana |D_suma - D_pomiar| w cyklu {med:.4f} rad, prog 0,05; cykli {int(inb.sum())})'.replace('H1341a', 'H1342a'))
        P(f'    raport: dps - J w przedzialach (srednio) {np.mean(c["dps"][:n][inb] - J[inb]):+.3e}; zmiana znaku sin D miedzy cyklami: pomiar {np.mean(np.diff(np.sign(np.sin(Dm[inb]))) != 0):.3f}, suma {np.mean(np.diff(np.sign(np.sin(Dp[inb]))) != 0):.3f}')
    P(f'H1342a (GLOWNA 1): {"TAK" if oka else "NIE"}')
    P('== A na granicy J_b (cykle t >= 5e3)')
    for sec_, fn, ch in [(1335, f'G150_{c}.txt', c) for c in CH] + [(1340, f'G250_{c}.txt', c) for c in CH] + [(1340, f'G150_{c}_u10.txt', c) for c in CH[:2]]:
        c = load(sec_, fn); W = 0.5 / MU[ch]; Dp = passsum(c['dps'], (c['rmin'] + c['rmax']) / 2, c['t'], c['J'], W, GAMC[ch]); m = c['t'] >= 5e3
        sm, sp = np.sin(c['thps'][m]), np.sin(Dp[m]); fm, fp = np.mean(np.diff(np.sign(sm)) != 0), np.mean(np.diff(np.sign(sp)) != 0); am, ap = np.mean(np.abs(sm)), np.mean(np.abs(sp))
        ok = abs(fm - fp) <= .05 and abs(am - ap) <= .05; okb &= ok
        P(f'  H1342b {fn[:-4]}: {"TAK" if ok else "NIE"} (zmiana znaku pomiar {fm:.3f} / suma {fp:.3f}; |sin D| pomiar {am:.4f} / suma {ap:.4f}; progi 0,05)')
    P(f'H1342b: {"TAK" if okb else "NIE"}')
if os.environ.get('SKIPB'): raise SystemExit
P('== B: zamknieta mapa (bez danych z archiwum): J0 0,95, puste pole, dps = J, r = J^2 / mu, T = 2 pi J^3 / mu, dJ = U0 T J sin D')
def runmap(mu, U0, gam, J0=0.95, tmax_u=0.2):
    W = 0.5 / mu; Js, ts, rs, Ms, Ds = [], [], [], [], []; J, t, Mb = J0, 0.0, 0.0
    lw = []
    while t * U0 < tmax_u:
        T = 2 * math.pi * J ** 3 / mu; r = J * J / mu; M = Mb + math.pi * J
        if Ms:
            a = np.array(Ms); w = np.exp(np.array(lw) - (r - np.array(rs)) ** 2 / (2 * W * W) - gam * (t + T / 2 - np.array(ts))); D = float(np.angle(np.sum(w * np.exp(-1j * (M - a)))))
        else: D = math.pi / 2   # first revolution: no earlier pass (guidance from the empty field undefined -> no drift assumed: sin D used = 0)
        Js.append(J); ts.append(t + T / 2); rs.append(r); Ms.append(M); Ds.append(D); lw.append(-(J * W / r) ** 2 / 2)
        dJ = U0 * T * J * math.sin(D) if len(Ms) > 1 else 0.0; Mb += 2 * math.pi * J; t += T; J += dJ
        if abs(J - 1) < .005:   # 1342 przebieg 2: zapis obiegu po przekroczeniu (wczesniej pominiety -> ostatni przedzial r = nan)
            Js.append(J); ts.append(t + math.pi * J ** 3 / mu); Ds.append(D); return np.array(Js), np.array(ts), np.array(Ds), t
    return np.array(Js), np.array(ts), np.array(Ds), float('nan')
def bins_r(J, t, U0):
    te = []
    for e in E:
        i = int(np.argmax(J >= e)) if (J >= e).any() else -1
        te.append(np.nan if i < 0 else (t[i] if i == 0 else t[i - 1] + (e - J[i - 1]) / (J[i] - J[i - 1]) * (t[i] - t[i - 1])))
    return 0.005 / np.diff(np.array(te)) / U0
RM = {'H_F0': [0.770, 0.828, 0.873, 0.908, 0.936, 0.958, 0.975, 0.988]}   # 1339 H (F0 = F1 do 6e-4); Ps 1339 do 1,1 %
TCAP = {'H_F0': 0.05183, 'H_F1': 0.05183, 'Ps_o': 0.05191, 'Ps_p': 0.05186}   # 1335 / 1337 / 1338
okm = okf = True
for ch in ('H_F0', 'Ps_o'):
    J, t, D, tc = runmap(MU[ch], U0B[ch], GAMC[ch]); rb = bins_r(J, t, U0B[ch]); ab = np.array([np.mean(np.abs(np.sin(D[(J >= E[i]) & (J < E[i + 1])]))) for i in range(8)])
    dt = tc * U0B[ch] / TCAP[ch] - 1; dr = float(np.max(np.abs(rb / np.array(RM['H_F0']) - 1))); ok = abs(dt) <= .02 and dr <= .03; okm &= ok
    a, ea = fita(ab); okf_ = abs(a - AMEAS[ch]) <= .3; okf &= okf_
    P(f'  {ch} (kanaly spinowe nie wchodza do mapy; {ch[:2]} oba): t U0 {tc * U0B[ch]:.5f} (pomiar {TCAP[ch]:.5f}, {dt:+.4f}); przejsc {len(J)}')
    P('    r/U0 mapa ' + ' '.join(f'{x:.4f}' for x in rb) + f'; 1339 ' + ' '.join(f'{x:.3f}' for x in RM['H_F0']) + f'; max |wzgl.| {dr:.4f}')
    P('    |sin D| mapa ' + ' '.join(f'{x:.4f}' for x in ab) + f'; a mapy {a:.3f} (dopasowanie {ea:.4f}), a z 1341 {AMEAS[ch]:.3f}')
    P(f'    H1342m {ch}: {"TAK" if ok else "NIE"} (progi t U0 2 %, r 3 %); H1342f {ch}: {"TAK" if okf_ else "NIE"} (|a_mapa - a_1341| <= 0,3)')
P(f'H1342m (GLOWNA 2): {"TAK" if okm else "NIE"}'); P(f'H1342f: {"TAK" if okf else "NIE"}')
P('== raport: mapa przy innych U0 i innym starcie')
for ch, u in (('H_F0', 1e-6), ('Ps_o', 8e-6)):
    J, t, D, tc = runmap(MU[ch], u, GAMC[ch]); P(f'  {ch} U0 {u:.0e}: t U0 {tc * u:.5f}')
for j0 in (0.90, 0.97):
    J, t, D, tc = runmap(MU['Ps_o'], U0B['Ps_o'], GAMC['Ps_o'], J0=j0); ab = np.array([np.mean(np.abs(np.sin(D[(J >= E[i]) & (J < E[i + 1])]))) if ((J >= E[i]) & (J < E[i + 1])).any() else np.nan for i in range(8)])
    P(f'  Ps_o start {j0:.2f}: t U0 (do |J - 1| < 0,005) {tc * U0B["Ps_o"]:.5f}; |sin D| ' + ' '.join(f'{x:.4f}' for x in ab))
P('kanaly: wodor F = 0, F = 1; Ps o-Ps, p-Ps -- w A kazdy osobno; mapa B nie zawiera spinu (jeden przebieg na uklad)')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1342.txt'), 'w').write('\n'.join(OUT) + '\n')
