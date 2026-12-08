# Audit 938: rules H938b, h, p, j + report (pre-registered in prereg938.txt).  Written after the start of the runs, before the results.
# Steps H (archive 923), H2 (archive 929), H4 (k 1 archive 929, k 0.5 / 2 out/runs).  Per run (ana911 meas): D, pos = R_ref(J, L) - R_ref(1, 1/2).
# Per step: k -> 0 limits (linear in k 0.5 / 1 / 2): E = s^2 R0 - F_cl, P = s^2 pos0, EJ = E - P; d1 = X(H2) - X(H), d2 = X(H4) - X(H2), o = log2(|d1| / |d2|).
import os, math, tarfile, numpy as np
D938 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D938, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D938; __file__ = os.path.join(D, 'ana938.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs')); _load = load; TW = 2 * math.pi
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
def eng(sp, mode): return {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', f"p912_{'proton' if sp == 'H' else 'positron'}_{mode}.txt"))}
s2 = (137.0 / eng('H', 'A')['alpha_inv']) ** 2; UE = lambda x: s2 * x * HA_EV * 1e6; FC = eng('P', 'B')['F_n1_L1'] / HA_MHZ * HA_EV * 1e6
PCH = ('pPs', 'oPs'); KT = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)); STS = ('H', 'H2', 'H4')
nmof = lambda ch, kt: f"P_P_P_{ch}_n1_L1_q10_{kt}"
def safe(f):
    try: return f()
    except Exception: return None
f4 = lambda x, f='+.4f': 'brak' if x is None else format(x, f)
A = {}
for sec, parts in (('923', ('runs923_1.tar.xz', 'runs923_2.tar.xz')), ('929', ('runs929_1.tar.xz', 'runs929_2.tar.xz'))):
    for part in parts:
        with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', part), 'r|xz') as tf:
            for m in tf:
                b = os.path.basename(m.name)
                if not (b.endswith('.txt') and '_n1_L1_q10_' in b and 'P_P_P_' in b): continue
                if sec == '923' and b.startswith('P_P_P_'): A[('H', b[:-4])] = tf.extractfile(m).read()
                if sec == '929' and b[:3] in ('H2_', 'H4_'): A[(b[:2], b[3:-4])] = tf.extractfile(m).read()
def lines(st, nm):
    if (st, nm) in A: return A[(st, nm)].decode().splitlines()
    p = os.path.join(O, f"{st}_{nm}.txt"); return open(p).read().splitlines() if st == 'H4' and os.path.exists(p) else None
pr("=== H938b: K (P_P_P_pPs_n1 q 10 k 1 przy H) = archiwum 923 bajtowo ===")
kn = nmof('pPs', 'k10'); kp = os.path.join(O, f"K_{kn}.txt"); okb = os.path.exists(kp) and ('H', kn) in A and open(kp, 'rb').read() == A[('H', kn)]
pr(f"  K: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H938b: {'TAK' if okb else 'NIE'} ({int(okb)} / 1)")
def mrun(ls, k):
    if ls is None: return None
    r = meas('x', ls, 1, 0.5, k)
    if 'Ek' not in r: return dict(st=r['st'] or 'za malo cykli', short=True)
    h, c, _ = load(ls); n_ = len(c['t']); i0 = int(0.8 * n_)
    spin = (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / TW
    r.update(short=False, pos=Rref(r['mu'], r['M'], r['C'], r['Jt'], r['Lk']) - Rref(r['mu'], r['M'], r['C'], 1.0, 0.5), y=(c['J_tot'] - spin)[i0:].mean() - 1, p=(c['dtheta-2pi'] / TW)[i0:].mean(), ncyc=n_)
    return r
MR = {(st, ch): [mrun(lines(st, nmof(ch, kt)), v) for kt, v in KT] for st in STS for ch in PCH}
pr("=== per bieg: D, s^2 pos, J_tot - 1, L - 1/2, y / p, trzymanie ===")
for (st, ch), rs in MR.items():
    for (kt, _), r in zip(KT, rs):
        if r is None: pr(f"  {st:2s} {ch} {kt}: brak"); continue
        if r['short']: pr(f"  {st:2s} {ch} {kt}: {r['st']}"); continue
        pr(f"  {st:2s} {ch} {kt}: s^2 D - F_cl {UE(r['D']) - FC:+.4f} | s^2 pos {UE(r['pos']):+.4f} ueV | J_tot - 1 {r['Jt'] - 1:+.4e} L - 1/2 {r['Lk'] - 0.5:+.4e} y/p {r['y'] / r['p']:+.4f} | cykle {r['ncyc']} | trzymanie {'T' if held(r) else 'N'}" + (f" | {r['st']}" if r['st'] else ''))
pr("=== H938h: 0 STOP i trzymanie T w seriach H4 (p-Ps, o-Ps) ===")
okh = True
for ch in PCH:
    rs = MR[('H4', ch)]; ok = all(r is not None and not r['short'] for r in rs) and bool(safe(lambda: serq(rs)['held'])); okh &= ok
    pr(f"  {ch}: {'T' if ok else 'N'}")
pr(f"H938h: {'TAK' if okh else 'NIE'}")
def k0(rs, key): return np.polyfit([r['k'] for r in rs], [r[key] for r in rs], 1)[1]
V = {}
for st in STS:
    for ch in PCH:
        rs = MR[(st, ch)]
        if any(r is None or r['short'] for r in rs): V[(st, ch)] = None; continue
        E = UE(serq(rs)['R0']) - FC; P = UE(k0(rs, 'pos'))
        V[(st, ch)] = dict(E=E, P=P, EJ=E - P, J=k0(rs, 'Jt') - 1, L=k0(rs, 'Lk') - 0.5, R=k0(rs, 'y') / k0(rs, 'p'))
def order(ch, key):
    x = [safe(lambda: V[(st, ch)][key]) for st in STS]
    if None in x: return None
    d1, d2 = x[1] - x[0], x[2] - x[1]; mono = d1 * d2 > 0; o = math.log2(abs(d1) / abs(d2)) if mono and d2 != 0 else None
    rich = x[2] + d2 / (2 ** o - 1) if o is not None and o > 0 else None
    return dict(x=x, d1=d1, d2=d2, mono=mono, o=o, rich=rich)
pr("=== granice k -> 0 przy H / H2 / H4: X, d1, d2, rzad o, ekstrapolacja Richardsona H -> 0 (z rzedem o) ===")
OR = {}
for ch in PCH:
    for key, lab in (('E', 'E  (D)'), ('P', 'P  (polozenie J)'), ('EJ', 'EJ (poziom przy J = 1)'), ('J', 'J_tot - 1'), ('L', 'L - 1/2'), ('R', 'R = y / p')):
        q = OR[(ch, key)] = order(ch, key)
        if q is None: pr(f"  {ch} {lab}: brak"); continue
        fm = '+.4f' if key in ('E', 'P', 'EJ', 'R') else '+.4e'
        pr(f"  {ch} {lab:24s}: " + ' / '.join(format(v, fm) for v in q['x']) + f" | d1 {q['d1']:{fm}} d2 {q['d2']:{fm}} | "
           + (f"rzad {q['o']:.2f}" if q['o'] is not None else 'niemonotoniczne') + (f" | H -> 0 {q['rich']:{fm}}" if q['rich'] is not None else ''))
def rule(key, lo, hi):
    ok = {}
    for ch in PCH:
        q = OR.get((ch, key)); ok[ch] = q is not None and q['mono'] and q['o'] is not None and lo <= q['o'] <= hi
    return ok
okp = rule('P', 1.5, 2.5); okj = rule('EJ', 1.5, float('inf'))
pr("=== H938p: czesc polozenia P monotoniczna, rzad w [1,5; 2,5] ===")
pr(f"H938p: " + ', '.join(f"{c} {'T' if okp[c] else 'N'}" for c in PCH) + f" -> {'TAK' if all(okp.values()) else 'NIE'}")
pr("=== H938j (GLOWNA J): poziom przy J = 1 EJ monotoniczny, rzad >= 1,5 ===")
pr(f"H938j (GLOWNA J): " + ', '.join(f"{c} {'T' if okj[c] else 'N'}" for c in PCH) + f" -> {'TAK' if all(okj.values()) else 'NIE'}")
pr("=== RAPORT linie: bez nowych liczb (wodor Z -2,36e-9 od Parthey 2011, F=0 / F=1 -2,55e-8 / -2,57e-8 (929); o-Ps +3,31e-7 od Fee 1993 przy H4 k 1 (930)) ===")
