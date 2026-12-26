# Audit 1351 (offline): lower bound of capture time from dJ/dt = U0 J sin D (1343): |dJ/dt| <= U0 J (gradient g = J, |sin D| <= 1), hence
# U0 (t_cap - t0) >= |ln(J_cap / J0)|.  All local1325 run archives with circular starts (1335, 1337, 1338, 1340, 1344, 1345, 1347), read from the
# tar members in memory.  Skipped: K_* (control copies), B1_k8 / P1_k8 (local1215), runs starting on a level (|J0 - n| <= 0.005, A_*).
# Rules H1351i, H1351w (prereg1351.txt).  python3 -B ana1351.py -> out/ana1351.txt.  ENV (code test): TARS1351 (comma list), NOWRITE.
import os, re, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
TARS = os.environ.get('TARS1351', ','.join(os.path.join(DD, '..', p) for p in ('section-1335/runs/runs1335_H.tar.xz', 'section-1335/runs/runs1335_Ps.tar.xz',
       'section-1337/runs/runs1337.tar.xz', 'section-1338/runs/runs1338.tar.xz', 'section-1340/runs/runs1340.tar.xz', 'section-1344/runs/runs1344.tar.xz',
       'section-1345/runs/runs1345.tar.xz', 'section-1347/runs/runs1347.tar.xz'))).split(',')
def chan(n):
    for c in ('H_F0', 'H_F1', 'Ps_o', 'Ps_p'):
        if c in n: return c
WIN = 20; oki = okw = True; RES = []
for tp in TARS:
    with tarfile.open(tp) as tf:
        for m in tf.getmembers():
            n = os.path.basename(m.name)
            if not n.endswith('.txt') or n.startswith(('K_', 'B1_', 'P1_')): continue
            ls = tf.extractfile(m).read().decode().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
            kap = float(re.search(r' KAPPA (\S+)', [l for l in ls if l.startswith('# 871 ')][0]).group(1)); u0 = -kap
            ix = [hd.index(h) for h in ('t', 'J_tot', 'Lcm', 'dtheta-2pi')]
            a = np.array([[float(l.split()[i]) for i in ix] for l in ls if l and l[0].isdigit()]); t = a[:, 0]; J = a[:, 1] + a[:, 2] * a[:, 3] / (2 * math.pi)
            nn = int(round(J[-1])); J0 = J[0]
            if abs(J0 - nn) <= .005: continue
            cap = np.abs(J - nn) < .005; ic = int(np.argmax(cap)) if cap.any() else -1
            dJ = np.abs(np.diff(J)); q = dJ / (u0 * J[:-1] * np.diff(t)); k = len(dJ) // WIN * WIN
            if ic >= 0: k = min(k, (ic // WIN) * WIN)   # windows before capture only (after capture J sits on the level)
            qw = (dJ[:k].reshape(-1, WIN).sum(1) / (u0 * (J[:k:WIN]) * (t[WIN:k + 1:WIN] - t[:k:WIN]))) if k >= WIN else np.array([np.nan])
            if ic >= 0:
                B = abs(math.log(J[ic] / J0)); R = u0 * (t[ic] - t[0]) / B; ok = R >= 0.99; oki &= ok
            else: B = R = float('nan'); ok = None
            okw_ = bool(np.nanmax(qw) <= 1.02); okw &= okw_
            RES.append((chan(n), n, u0, J0, nn, R, ok, float(np.nanmax(qw)), float(np.max(q[:max(ic, 1)] if ic > 0 else q))))
            P(f'  {os.path.basename(tp)[:-7]:12s} {n:16s} U0 {u0:.0e} J0 {J0:.4f} -> n {nn}: ' + (f't U0 {u0 * (t[ic] - t[0]):.5f}, granica {B:.5f}, R {R:.4f} {"TAK" if ok else "NIE"}' if ic >= 0 else 'bez wychwytu w biegu')
              + f'; max okna {WIN} cykli {np.nanmax(qw):.4f} {"TAK" if okw_ else "NIE"}; raport max na cykl {RES[-1][-1]:.4f}')
P('== podsumowanie po kanalach (biegi z wychwytem)')
for c in ('H_F0', 'H_F1', 'Ps_o', 'Ps_p'):
    rr = [r for r in RES if r[0] == c and r[6] is not None]
    if rr: i = int(np.argmin([r[5] for r in rr])); P(f'  {c}: biegow z wychwytem {len(rr)}, min R {rr[i][5]:.4f} ({rr[i][1]}), max okna {max(r[7] for r in RES if r[0] == c):.4f}')
P(f'H1351i (GLOWNA): {"TAK" if oki else "NIE"} (U0 (t_cap - t0) >= 0,99 |ln(J_cap / J0)| w kazdym biegu z wychwytem)')
P(f'H1351w: {"TAK" if okw else "NIE"} (|dJ| / (U0 J dt) w oknach {WIN} cykli <= 1,02 w kazdym biegu)')
P('kanaly: wodor F = 0, F = 1; Ps o-Ps, p-Ps -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1351.txt'), 'w').write('\n'.join(OUT) + '\n')
