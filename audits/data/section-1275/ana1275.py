# Audit 1275: basin of n = 1 from below (local878.cpp, as 880 / 1273).  Verdicts V, H1275d, H1275s, H1275w (prereg1275.txt) -> out/ana1275.txt.
# Parsing and J_phi / LOCK_phi / t_wych exactly as ana1273.py; slope v = linear fit of J_phi for t >= 5e3, with its standard error (np.polyfit cov).
import os, glob, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def load(p):
    hdr = {}; rows = []; stop = False
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# STOP'): stop = True
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    end = any(l.startswith('# END') for l in open(p))
    return hdr, (np.array(rows) if rows else np.zeros((0, 13))), stop, end
CHN = {('H', -0.5): 'F0', ('H', 0.5): 'F1', ('P', -0.5): 'p-Ps', ('P', 0.5): 'o-Ps'}
def summ(name):
    h, q, stop, end = load(os.path.join(O, name + '.txt')); sp = 'H' if h['M1'] > 2 else 'P'; n = len(q)
    r = dict(name=name, sp=sp, ch=CHN[sp, h['MS1']], N0=h['N0'], stop=stop, end=end, cyc=n)
    Jp = q[:, 2] - (h['MS1'] * q[:, 7] + h['MS2'] * q[:, 8]) / (2 * math.pi); t = q[:, 1]; rat = q[int(0.8 * n):, 4].mean() / q[0, 4]
    u = t >= 5e3; c, cov = np.polyfit(t[u], Jp[u], 1, cov=True); v, se = float(c[0]), float(math.sqrt(cov[0, 0]))
    nn = int(np.floor(Jp[-1] + 0.5)); k0 = int(0.8 * n); J = Jp[k0:].mean(); dr = abs(Jp[int(0.9 * n):].mean() - Jp[int(0.7 * n):k0].mean())
    lock = end and not stop and rat > 0.8 and dr < 0.002 and abs(J - nn) < 0.005
    cap = np.where(np.abs(Jp - 1) < 0.005)[0]; tc = float(t[cap[0]]) if len(cap) else float('nan')
    r.update(rat=rat, v=v, se=se, Jend=float(Jp[-1]), nn=nn, Jk=J, dr=dr, lock=lock, tc=tc, ok=end and not stop and rat > 0.8); return r
names = sorted(os.path.basename(p)[:-4] for p in glob.glob(os.path.join(O, '*.txt')))
R = {nm: summ(nm) for nm in names}
P('=== biegi 1275 ===')
for r in R.values():
    P(f"  {r['name']:10s} {r['ch']:5s} N0 {r['N0']:.2f} obiegi {r['cyc']:7d} END {r['end']} STOP {r['stop']} L_k/L0 {r['rat']:.4f} v(J_phi) {r['v']:+.3e} +- {r['se']:.1e} /j.a. "
      f"J_phi koniec {r['Jend']:.6f} LOCK_phi {'T' if r['lock'] else 'N'} (n {r['nn']}) t_wych(n 1) {r['tc']:.0f}")
V = len(R) == 24 and all(r['ok'] for r in R.values()); P(f"V (24 biegi END bez STOP, L_k/L0 > 0,8): {'TAK' if V else 'NIE'}")
MOD = {'H': {30: -8.612e-13, 50: 4.135e-11, 80: 4.852e-09, 90: 2.113e-08}, 'P': {30: -1.718e-12, 50: 8.259e-11, 80: 9.695e-09, 90: 4.222e-08}}
TC = {'H': 3.836e5, 'P': 1.927e5}
CH = ['F0', 'F1', 'p-Ps', 'o-Ps']; tag = {'F0': 'H_F0', 'F1': 'H_F1', 'p-Ps': 'P_pPs', 'o-Ps': 'P_oPs'}; SP = {'F0': 'H', 'F1': 'H', 'p-Ps': 'P', 'o-Ps': 'P'}
ctl = {'H': 'H_F0', 'P': 'P_pPs'}
okd = True
for c in CH:
    s = []
    for N0 in (80, 90):
        v = R[f'G{N0}_{tag[c]}']['v']; vm = MOD[SP[c]][N0]; g = v > 0 and abs(v / vm - 1) <= 0.30; okd &= g; s.append(f"{N0 / 100:.2f}: {v:+.3e} (model {vm:+.3e}, {v / vm - 1:+.3f}) {'T' if g else 'N'}")
    P(f"  {c:5s}: " + '; '.join(s))
P(f"H1275d (GLOWNA; 0,80 / 0,90: v > 0 i do 30 % modelu, 8/8): {'TAK' if okd else 'NIE'}")
cnt = {30: [], 50: []}
for N0 in (30, 50):
    for c in CH:
        r = R[f'G{N0:02d}_{tag[c]}']; k = R[f'K{N0:02d}_{ctl[SP[c]]}']; d = r['v'] - k['v']; se = math.hypot(r['se'], k['se'])
        o = 'ku 1' if d > 3 * se else ('ku 0' if d < -3 * se else 'nierozstrzygniete'); cnt[N0].append(o)
        P(f"  {N0 / 100:.2f} {c:5s}: v {r['v']:+.3e}, kontrola KAPPA 0 {k['v']:+.3e}, roznica {d:+.3e} +- {se:.1e} (model {MOD[SP[c]][N0]:+.3e}) -> {o}")
P(f"H1275s (0,50 'ku 1' 4/4 i 0,30 'nierozstrzygniete' 4/4): 0,50 {cnt[50]}; 0,30 {cnt[30]} -> "
  f"{'TAK' if all(x == 'ku 1' for x in cnt[50]) and all(x == 'nierozstrzygniete' for x in cnt[30]) else 'NIE'}")
okw = True
for c in CH:
    r = R[f'L95_{tag[c]}']; tm = TC[SP[c]]; g = r['lock'] and r['nn'] == 1 and abs(r['tc'] / tm - 1) <= 0.30; okw &= g
    P(f"  L 0,95 {c:5s}: LOCK_phi {'T' if r['lock'] else 'N'} na n {r['nn']}, J_phi,k {r['Jk']:.6f}, t_wych {r['tc']:.0f} (model {tm:.3e}, {r['tc'] / tm - 1:+.3f}) -> {'T' if g else 'N'}")
P(f"H1275w (wychwyt 0,95 -> 1 do konca, t_wych do 30 % modelu, 4/4): {'TAK' if okw else 'NIE'}")
P('RAPORT stosunek Ps / H (model 2,00): ' + '; '.join(f"{N0 / 100:.2f} {R[f'G{N0:02d}_P_oPs']['v'] / R[f'G{N0:02d}_H_F0']['v']:.4f}" for N0 in (50, 80, 90)))
P('kanaly: wodor F = 0 (MS1 -1/2) / F = 1 (+1/2), pozytonium p-Ps / o-Ps osobno; kontrola KAPPA 0 tylko w kanale MS1 -1/2 (F0, p-Ps)')
open(os.path.join(D, 'out', 'ana1275.txt'), 'w').write('\n'.join(OUT) + '\n')
