# Audit 1337: rules K1, H1337h, H1337p, H1337f, H1337c (prereg1337.txt).  python3 -B ana1337.py -> out/ana1337.txt
# ENV (smoke test only): RUNS1337 = other run dir, NOWRITE = no out file.
# References unpacked from archives to scratch u1337: 1207 S1_ZP_k4 / k8, 1217 B1_k4 O1_k4 O1_k8 P1_k4, 1335 L95_Ps_o / L95_Ps_p.
import os, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); RUNS = os.path.join(DD, 'out', 'runs'); OUT = []
p = os.path.join(DD, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
RUNS = os.environ.get('RUNS1337', os.path.join(DD, 'out', 'runs')); U = '/tmp/claude-1000/s/069245006898/scratchpad/u1337'   # assigned after exec (exec overwrites D, RUNS)
def P(t): OUT.append(t); print(t, flush=True)
mu = 0.5; n = 1; MHZ = 4.135667696e-3; WL = (1e5, 2e5)
for sec_, tarn, names in ((1207, 'runs1207.tar.xz', ('S1_ZP_k4.txt', 'S1_ZP_k8.txt')), (1217, 'runs1217.tar.xz', ('B1_k4.txt', 'O1_k4.txt', 'O1_k8.txt', 'P1_k4.txt')),
                          (1335, 'runs1335_Ps.tar.xz', ('L95_Ps_o.txt', 'L95_Ps_p.txt'))):
    dst = os.path.join(U, str(sec_))
    if not all(os.path.exists(os.path.join(dst, 'runs', x)) for x in names):
        os.makedirs(dst, exist_ok=True)
        with tarfile.open(os.path.join(DD, '..', f'section-{sec_}', 'runs', tarn)) as tf:
            tf.extractall(dst, members=[m for m in tf.getmembers() if os.path.basename(m.name) in names], filter='data')
def ref(sec_, x): return os.path.join(U, str(sec_), 'runs', x)

# ---- K1: determinism of the local1325 build against the 1335 archive (data rows with t <= 2e4) ----
def rows(fn, tmax): return [l for l in open(fn).read().splitlines() if l and l[0].isdigit() and float(l.split()[1]) <= tmax]
ka, kb = rows(os.path.join(RUNS, 'K_L95_Ps_p.txt'), 2e4), rows(ref(1335, 'L95_Ps_p.txt'), 2e4)
k1 = len(ka) > 100 and ka == kb[:len(ka)] and len(ka) >= len(kb) - 1
P(f'K1: {"TAK" if k1 else "NIE"} ({len(ka)} / {len(kb)} wierszy t <= 2e4 identycznych: {ka == kb[:len(ka)]})')

# ---- A: p-Ps 1S at k8 (as ana1217) ----
def lev(fn):
    c = cols(fn); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = slice(2, 22); k = mu / n ** 3; dE, dJ = c['EJa'] - c['EJi'], c['dJc']
    cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean()); R = dict(t=c['t'], E=HA * (c['EJs'] - cm), x=c['L'] - c['Lcm'] - .5)
    u = (c['t'] >= WL[0]) & (c['t'] <= WL[1]); ls = open(fn).read().splitlines(); nc = [l for l in ls if l.startswith('# 947 contacts')]
    ok = any(l.startswith('# END') for l in ls[-3:]) and not any('STOP' in l for l in ls)
    return dict(E=av(R, 'E', *WL), J=float(J[u].mean()), x=av(R, 'x', *WL), ok=ok, con=nc[0].split()[3:6:2] if nc else None)
r = {m: lev(ref(1217, m + '.txt')) for m in ('B1_k4', 'O1_k4', 'O1_k8', 'P1_k4')}; r.update({m: lev(os.path.join(RUNS, m + '.txt')) for m in ('B1_k8', 'P1_k8')})
z = {k: lev(ref(1207, f'S1_ZP_{k}.txt')) for k in ('k4', 'k8')}
okh = True
for m in ('B1_k8', 'P1_k8'):
    q = r[m]; h = q['ok'] and abs(q['J'] - n) <= 1e-4 and abs(q['x']) <= 1e-3 and q['con'] and q['con'][0] == q['con'][1]; okh &= bool(h)
    P(f"  {m}: END bez STOP {q['ok']}, J - 1 {q['J'] - n:+.3e}, x {q['x']:+.3e}, kontakty / zdarzenia {q['con']}; E - E(S1_ZP_k8) {q['E'] - z['k8']['E']:+.3f} MHz")
P(f"H1337h: {'TAK' if okh else 'NIE'}")
def u(v): return f'{v:+.3f} MHz = {v * MHZ:+.3e} ueV'
Cp4, Cp8 = r['P1_k4']['E'] - r['B1_k4']['E'], r['P1_k8']['E'] - r['B1_k8']['E']; Co4, Co8 = r['O1_k4']['E'] - r['B1_k4']['E'], r['O1_k8']['E'] - r['B1_k8']['E']
B4, B8 = r['B1_k4']['E'] - z['k4']['E'], r['B1_k8']['E'] - z['k8']['E']; F4, F8 = r['O1_k4']['E'] - r['P1_k4']['E'], r['O1_k8']['E'] - r['P1_k8']['E']
qp, qf = Cp8 / Cp4 - 1, F8 / F4 - 1
P(f"H1337p (GLOWNA): {'TAK' if abs(qp) <= .01 else 'NIE'} (p-Ps C(p) = P1 - B1: k4 {Cp4:+.3f}, k8 {Cp8:+.3f} MHz; k8 / k4 - 1 = {qp:+.2e}, prog 0,01; roznica {u(Cp8 - Cp4)})")
P(f"H1337f: {'TAK' if abs(qf) <= .01 else 'NIE'} (nadsubtelna 1S O1 - P1: k4 {F4:+.3f}, k8 {F8:+.3f} MHz; k8 / k4 - 1 = {qf:+.2e}; roznica {u(F8 - F4)})")
P(f"  raport: o-Ps C(o) = O1 - B1 k4 {Co4:+.3f}, k8 {Co8:+.3f} (k8 / k4 - 1 {Co8 / Co4 - 1:+.2e}); B (Darwin) k4 {B4:+.3f}, k8 {B8:+.3f} MHz;"
  f" C(p) / C(o) k4 {Cp4 / Co4:+.5f}, k8 {Cp8 / Co8:+.5f} (LO -3/4)")
m_, sg = 203389.1, .74
for k, F in (('k4', F4), ('k8', F8)):
    P(f'  nadsubtelna {k}: {F:.3f} MHz = {299792.458 / F:.4f} mm = {F * MHZ:.4f} ueV; - Ritter 1984 203 389,1(0,74): {u(F - m_)} ({(F - m_) / sg:+.0f} sigma)')

# ---- B: capture time vs U0 (as ana1335: first |J - 1| < 0.005) ----
def capt(fn):
    ls = open(fn).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = {h: a[:, i] for i, h in enumerate(hd)}
    t, J = c['t'], c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); w = np.where(np.abs(J - 1) < 0.005)[0]
    stop = any('STOP' in l for l in ls); return (float(t[w[0]]) if len(w) else None), float(t[-1]), stop
okc = True
for ch in ('Ps_o', 'Ps_p'):
    T = {4e-6: capt(ref(1335, f'L95_{ch}.txt')), 2e-6: capt(os.path.join(RUNS, f'L95_{ch}_u2.txt')), 8e-6: capt(os.path.join(RUNS, f'L95_{ch}_u8.txt'))}
    for U0, (tc, te, st) in sorted(T.items()): P(f'  {ch} U0 {U0:.0e}: wychwyt {tc} (koniec {te:.0f}, STOP {st}); t x U0 = {tc * U0 if tc else float("nan"):.5f}')
    good = all(T[k][0] for k in T) and not any(T[k][2] for k in T)
    q2 = T[2e-6][0] * 2e-6 / (T[4e-6][0] * 4e-6) - 1 if good else float('nan'); q8 = T[8e-6][0] * 8e-6 / (T[4e-6][0] * 4e-6) - 1 if good else float('nan')
    c = good and abs(q2) <= .1 and abs(q8) <= .1; okc &= c
    P(f'  H1337c {ch}: {"TAK" if c else "NIE"} (t U0 / (t U0)_4e-6 - 1: 2e-6 {q2:+.3f}, 8e-6 {q8:+.3f}; prog 0,1)')
P(f'H1337c: {"TAK" if okc else "NIE"}')
P('kanaly: p-Ps -- P1 (+1/2, -1/2), L95_Ps_p (MS2 -1/2); o-Ps -- O1 (+1/2, +1/2), L95_Ps_o; B1 bez spinu wspolne; nadsubtelna = o-Ps - p-Ps')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1337.txt'), 'w').write('\n'.join(OUT) + '\n')
