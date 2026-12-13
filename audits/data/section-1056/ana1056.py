# Audit 1056: n = 3 locks on J_phi, C 137, 4 channels -- verdicts H1056c, o, u, j, s, w + report -> out/ana1056.txt.
# Written after prereg1056.txt and the launch, before any result.  load / summ / row copied unchanged from ../section-880/ana880.py.
import os, glob, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
HZ = 6.579683920502e9; HC = 1239.84198433; EVH = 27.211386245988
def load(p):
    hdr = {}; rows = []; stop = False
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# STOP'): stop = True
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    return hdr, (np.array(rows) if rows else np.zeros((0, 13))), stop
def summ(p):
    name = os.path.basename(p)[:-4]; h, q, stop = load(p); n = len(q); nn = round(h['N0']); sp = 'H' if h['M1'] > 2 else 'Ps'
    ch = {(-0.5, 0.5): 'F0', (0.5, 0.5): 'F1'}.get((h['MS1'], h['MS2']), '-')
    if sp == 'Ps' and ch != '-': ch = {'F0': 'p-Ps', 'F1': 'o-Ps'}[ch]
    r = dict(name=name, sp=sp, ch=ch, n=nn, N0=h['N0'], e=h['E0'], w=h['W'], C=h['C'], cyc=n, stop=stop)
    if n < 10: r.update(ok=False, cls='SPADA' if stop else '?', lock=False); return r
    Jp = q[:, 2] - (h['MS1'] * q[:, 7] + h['MS2'] * q[:, 8]) / (2 * math.pi); k0 = int(0.8 * n)
    J = Jp[k0:].mean(); dr = abs(Jp[int(0.9 * n):].mean() - Jp[int(0.7 * n):k0].mean()); L0 = q[0, 4]; rat = q[k0:, 4].mean() / L0
    cls = 'SPADA' if (stop or rat < 0.2) else ('TRZYMA' if rat > 0.8 else 'POSREDNIE'); fin = bool(np.all(np.isfinite(q))) and not stop
    lock = fin and cls == 'TRZYMA' and dr < 0.002 and abs(J - nn) < 0.005
    cap = np.where(np.abs(Jp - nn) < 0.005)[0]; tc = q[cap[0], 1] if len(cap) else float('nan')
    r.update(ok=True, L0=L0, rat=rat, rmin=q[:, 9].min(), Jorb=q[k0:, 2].mean(), spin=(q[k0:, 2] - Jp[k0:]).mean(), Jp=J, dr=dr, cls=cls, lock=lock, tc=tc,
             A0=q[0, 3], Ak=q[-1, 3], E0=q[0, 6], Ek=q[-1, 6], Ekm=q[k0:, 6].mean(), tend=q[-1, 1])
    return r
def row(r):
    if not r['ok']: return f"  {r['name']:9s} {r['sp']:2s} {r['ch']:5s} cykli {r['cyc']} -- {r['cls']}"
    return (f"  {r['name']:9s} {r['sp']:2s} {r['ch']:5s} n {r['n']} e {r['e']:.2f} N0 {r['N0']:.2f} obiegi {r['cyc']:6d} L0 {r['L0']:.4f} L_k/L0 {r['rat']:.4f} rmin {r['rmin']:.4f}"
            f"  J {r['Jorb']:.6f} spin {r['spin']:+.3e} J_phi {r['Jp']:.6f} dryf {r['dr']:.1e} LOCK_phi {'T' if r['lock'] else 'N'}  t_wych {r['tc']:.0f}  {r['cls']}{'  STOP' if r['stop'] else ''}")
R = {os.path.basename(p)[:-4]: summ(p) for p in sorted(glob.glob(os.path.join(O, '*.txt')))}
pr("=== wszystkie biegi 1056 ==="); [pr(row(r)) for r in R.values()]
lg = open(os.path.join(D, 'out', 'runs1056.log')).read(); okc = 'C IDENT' in lg
pr(f"H1056c (kontrola = 880 O_P2_pPs bajt w bajt): {'TAK' if okc else 'NIE'}")
CHS = ('F0', 'F1', 'p-Ps', 'o-Ps'); get = lambda arm, ch: next(r for x, r in R.items() if x.startswith(arm + '_') and r['ch'] == ch)
V = {}
for arm, key in (('O', 'o'), ('U', 'u')):
    s = [get(arm, ch) for ch in CHS]; V[key] = all(r['ok'] and r['lock'] for r in s)
    pr(f"H1056{key} ({arm}: LOCK_phi {sum(r['ok'] and r['lock'] for r in s)}/4 -- " + ', '.join(f"{r['ch']} {'T' if r['ok'] and r['lock'] else 'N'}" for r in s) + f"): {'TAK' if V[key] else 'NIE'}")
okj = True
for ch in CHS:
    o, u = get('O', ch), get('U', ch); d = abs(o['Jp'] - u['Jp']) if o['ok'] and u['ok'] else float('inf'); g = d < 1e-4; okj &= g
    pr(f"  {ch:5s}: J_phi O {o.get('Jp', float('nan')):.7f} U {u.get('Jp', float('nan')):.7f} |d| {d:.1e} {'T' if g else 'N'};  E_k O {o.get('Ekm', float('nan')):.10f} U {u.get('Ekm', float('nan')):.10f}")
V['j'] = okj; pr(f"H1056j (jedna blokada, |dJ_phi| < 1e-4, 4/4): {'TAK' if okj else 'NIE'}")
PRED = {'F0': 1.4789e-6, 'F1': 1.4879e-6, 'o-Ps': 2.2233e-6}; oks = True
for ch in CHS:
    r = get('O', ch)
    if ch == 'p-Ps': g = r['ok'] and abs(r['spin']) < 1e-9; pr(f"  O p-Ps: |spin_k| {abs(r.get('spin', float('nan'))):.1e} < 1e-9 {'T' if g else 'N'}")
    else: dev = r['spin'] / PRED[ch] - 1 if r['ok'] else float('nan'); g = abs(dev) < 0.02; pr(f"  O {ch}: spin_k {r.get('spin', float('nan')):+.4e} wobec {PRED[ch]:.4e} (880 n 1 / 9): {dev:+.4f} {'T' if g else 'N'}")
    oks &= bool(g)
V['s'] = oks; pr(f"H1056s (skala spinu ~1/n^2): {'TAK' if oks else 'NIE'}")
okw = True
for x, r in R.items():
    if x.startswith('C_'): continue
    g = r['ok'] and r['tc'] <= 37500; okw &= g; pr(f"  {x}: t_wych {r.get('tc', float('nan')):.0f} (TEND {r.get('tend', float('nan')):.0f}) {'T' if g else 'N'}")
V['w'] = okw; pr(f"H1056w (wychwyt <= TEND / 4 = 37 500, 8/8): {'TAK' if okw else 'NIE'}")
pr("=== RAPORT ===")
for ch in CHS:
    for arm in 'OU':
        r = get(arm, ch); sp = r['sp']; GT = 1e-3 * 2 * math.pi * 27 * (1 if sp == 'H' else 2); a = 0.022 if sp == 'H' else 0.010
        pr(f"  {arm} {ch:5s}: J_phi - 3 {r['Jp'] - 3:+.3e} (872: -a (Gamma T)^2 / n = {-a * GT**2 / 3:+.2e}), L_k/L0 {r['rat']:.4f}, obiegi {r['cyc']}")
E2 = {}
import tarfile
with tarfile.open(os.path.join(D, '..', 'section-880', 'runs', 'runs880.tar.xz')) as tf:
    for nm, ch in (('O_H2_F0', 'F0'), ('O_H2_F1', 'F1'), ('O_P2_pPs', 'p-Ps'), ('O_P2_oPs', 'o-Ps')):
        import tempfile
        with tempfile.NamedTemporaryFile('wb', suffix='.txt', delete=False) as f: f.write(tf.extractfile(f'runs/{nm}.txt').read()); tmp = f.name
        E2[ch] = summ(tmp)['Ekm']; os.unlink(tmp)
for ch in CHS:
    r = get('O', ch); mu = 1 / (1 + 1 / 1836.15267343) if r['sp'] == 'H' else 0.5
    dE = r['Ekm'] - E2[ch]; dB = mu / 2 * (1 / 4 - 1 / 9); f = dE * HZ; lam = HC / (dE * EVH)
    pr(f"  linia 3 -> 2 {ch:5s}: {f:,.1f} MHz = {lam:.4f} nm = {dE * EVH:.6f} eV; Bohr {dB * HZ:,.1f} MHz; model - Bohr {f - dB * HZ:+,.1f} MHz ({(dE / dB - 1):+.3e}) = {(dE - dB) * EVH * 1e6:+.1f} ueV")
pr("=== WERDYKTY ===")
for k in 'coujsw': pr(f"H1056{k}: {'TAK' if (okc if k == 'c' else V[k]) else 'NIE'}")
