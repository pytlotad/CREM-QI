# Audit 939: rules H939b, h, o, s, a + report (pre-registered in prereg939.txt).  Written after the start of the runs, before the results.
# Steps H (archive 923), H2 (archive 929), H4 (k 1 archive 929, k 0.5 / 2 archive 938), H8 (out/runs).  Per run, last 20 % of cycles (ana911 meas):
# D = <Eev> + mu / 2 <J_tot>^2; parts A = <Eev>, B = mu / 2 J^2, Kv = <Kev>, U = A - Kv, A1 = <Eev1>, A0 = <EJ> (raw column).  ueV via s^2.
# Fit 3: X(h) = X0 + a h + b h^2 exactly through three steps (h in units of H, so a = aH).
import os, math, tarfile, numpy as np
D939 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D939, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D939; __file__ = os.path.join(D, 'ana939.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs')); _load = load; TW = 2 * math.pi
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJraw'] = c['EJ']; c['EJ'] = c['Eev']
    return h, c, st
def eng(sp, mode): return {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', f"p912_{'proton' if sp == 'H' else 'positron'}_{mode}.txt"))}
s2 = (137.0 / eng('H', 'A')['alpha_inv']) ** 2; UE = lambda x: s2 * x * HA_EV * 1e6; FC = eng('P', 'B')['F_n1_L1'] / HA_MHZ * HA_EV * 1e6
PCH = ('pPs', 'oPs'); KT = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)); STS = ('H', 'H2', 'H4', 'H8'); HS = {'H': 1.0, 'H2': 0.5, 'H4': 0.25, 'H8': 0.125}
nmof = lambda ch, kt: f"P_P_P_{ch}_n1_L1_q10_{kt}"
def safe(f):
    try: return f()
    except Exception: return None
A = {}
for sec, parts in (('923', ('runs923_1.tar.xz', 'runs923_2.tar.xz')), ('929', ('runs929_1.tar.xz', 'runs929_2.tar.xz')), ('938', ('runs938.tar.xz',))):
    for part in parts:
        with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', part), 'r|xz') as tf:
            for m in tf:
                b = os.path.basename(m.name)
                if not (b.endswith('.txt') and '_n1_L1_q10_' in b and 'P_P_P_' in b): continue
                if sec == '923' and b.startswith('P_P_P_'): A[('H', b[:-4])] = tf.extractfile(m).read()
                if sec in ('929', '938') and b[:3] in ('H2_', 'H4_'): A[(b[:2], b[3:-4])] = tf.extractfile(m).read()
def lines(st, nm):
    if (st, nm) in A: return A[(st, nm)].decode().splitlines()
    p = os.path.join(O, f"{st}_{nm}.txt"); return open(p).read().splitlines() if st == 'H8' and os.path.exists(p) else None
pr("=== H939b: K (P_P_P_pPs_n1 q 10 k 1 przy H) = archiwum 923 bajtowo ===")
kn = nmof('pPs', 'k10'); kp = os.path.join(O, f"K_{kn}.txt"); okb = os.path.exists(kp) and ('H', kn) in A and open(kp, 'rb').read() == A[('H', kn)]
pr(f"  K: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H939b: {'TAK' if okb else 'NIE'} ({int(okb)} / 1)")
def mrun(ls, k):
    if ls is None: return None
    r = meas('x', ls, 1, 0.5, k)
    if 'Ek' not in r: return dict(st=r['st'] or 'za malo cykli', short=True)
    h, c, _ = load(ls); n_ = len(c['t']); i0 = int(0.8 * n_); m = lambda x: x[i0:].mean()
    spin = (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / TW; B = r['mu'] / (2 * r['Jt'] ** 2)
    r.update(short=False, held=held(r), XD=UE(r['D']) - FC, XA=UE(r['Ek']), XB=UE(B), XK=UE(m(c['Kev'])), XU=UE(r['Ek'] - m(c['Kev'])),
             XA1=UE(m(c['Eev1']) - r['Ek']), XA0=UE(m(c['EJraw']) - r['Ek']), y=m(c['J_tot'] - spin) - 1, p=m(c['dtheta-2pi'] / TW), ncyc=n_)
    return r
MR = {(st, ch, kt): mrun(lines(st, nmof(ch, kt)), v) for st in STS for ch in PCH for kt, v in KT}
pr("=== per bieg: s^2 D - F_cl, czesci A = <Eev>, B = mu / 2 J^2 [ueV], J_tot - 1, y / p, trzymanie ===")
for (st, ch, kt), r in MR.items():
    if r is None: pr(f"  {st:2s} {ch} {kt}: brak"); continue
    if r['short']: pr(f"  {st:2s} {ch} {kt}: {r['st']}"); continue
    pr(f"  {st:2s} {ch} {kt}: D {r['XD']:+.4f} | A {r['XA']:+.4f} B {r['XB']:+.4f} | Kv {r['XK']:+.4f} U {r['XU']:+.4f} | A1-A {r['XA1']:+.2e} A0-A {r['XA0']:+.2e}"
       f" | J_tot - 1 {r['Jt'] - 1:+.4e} y/p {r['y'] / r['p']:+.4f} | cykle {r['ncyc']} | trzymanie {'T' if r['held'] else 'N'}" + (f" | {r['st']}" if r['st'] else ''))
pr("=== H939h: 0 STOP i trzymanie T w 6 biegach H8 ===")
h8 = [MR[('H8', ch, kt)] for ch in PCH for kt, _ in KT]; okh = all(r is not None and not r['short'] and not r['st'] and r['held'] for r in h8)
pr(f"  biegi {sum(r is not None for r in h8)} / 6, dobre {sum(r is not None and not r['short'] and not r['st'] and r['held'] for r in h8)}"); pr(f"H939h: {'TAK' if okh else 'NIE'}")
def fit3(sts, ch, kt, key):
    rs = [MR[(st, ch, kt)] for st in sts]
    if any(r is None or r['short'] for r in rs): return None
    b, a, x0 = np.polyfit([HS[st] for st in sts], [r[key] for r in rs], 2); return dict(x0=x0, a=a, b=b)
PRED = {('pPs', 'k05'): 24.0001, ('pPs', 'k10'): 40.1082, ('pPs', 'k20'): 72.3050, ('oPs', 'k05'): 24.2052, ('oPs', 'k10'): 40.3156, ('oPs', 'k20'): 72.5181}
pr("=== H939o (GLOWNA O): D(H8) wobec przewidywania dopasowania 3 z (H, H2, H4), |roznica| <= 0,015 ueV ===")
oko = {}
for ch in PCH:
    for kt, _ in KT:
        f = fit3(('H', 'H2', 'H4'), ch, kt, 'XD'); r = MR[('H8', ch, kt)]
        if f is None or r is None or r['short']: oko[(ch, kt)] = False; pr(f"  {ch} {kt}: brak"); continue
        pv = f['x0'] + f['a'] / 8 + f['b'] / 64; d = r['XD'] - pv; oko[(ch, kt)] = abs(d) <= 0.015
        r4 = MR[('H4', ch, kt)]['XD']; r2 = MR[('H2', ch, kt)]['XD']
        pr(f"  {ch} {kt}: D(H8) {r['XD']:+.4f} przew. {pv:+.4f} (prereg {PRED[(ch, kt)]:+.4f}) roznica {d:+.4f} | d3 {r['XD'] - r4:+.4f} (d2 {r4 - r2:+.4f}, d3 / d2 {(r['XD'] - r4) / (r4 - r2):+.3f}) {'T' if oko[(ch, kt)] else 'N'}")
pr(f"H939o (GLOWNA O): {sum(oko.values())} / 6 -> {'TAK' if all(oko.values()) else 'NIE'}")
pr("=== H939s: dopasowanie 3 z (H2, H4, H8): k aH rowne w trzech k (+/-15 % sredniej) ===")
oks = {}
for ch in PCH:
    fs = [fit3(('H2', 'H4', 'H8'), ch, kt, 'XD') for kt, _ in KT]
    if None in fs: oks[ch] = False; pr(f"  {ch}: brak"); continue
    ka = [v * f['a'] for (_, v), f in zip(KT, fs)]; mn = np.mean(ka); oks[ch] = all(abs(x - mn) <= 0.15 * abs(mn) for x in ka)
    pr(f"  {ch}: aH " + ' / '.join(f"{f['a']:+.4f}" for f in fs) + " | k aH " + ' / '.join(f"{x:+.4f}" for x in ka) + f" (srednia {mn:+.4f}) | bH^2 " + ' / '.join(f"{f['b']:+.4f}" for f in fs) + f" -> {'T' if oks[ch] else 'N'}")
pr(f"H939s: " + ', '.join(f"{c} {'T' if oks[c] else 'N'}" for c in PCH) + f" -> {'TAK' if all(oks.values()) else 'NIE'}")
pr("=== H939a: dopasowanie 3 z (H, H2, H4) dla A i B: |aH(B)| <= 0,3 |aH(D)| w 3 / 3 k ===")
oka = {}
for ch in PCH:
    ok = True
    for kt, _ in KT:
        fD, fA, fB = (fit3(('H', 'H2', 'H4'), ch, kt, k) for k in ('XD', 'XA', 'XB')); t = abs(fB['a']) <= 0.3 * abs(fD['a']); ok &= t
        pr(f"  {ch} {kt}: aH D {fD['a']:+.4f} | A {fA['a']:+.4f} B {fB['a']:+.4f} | bH^2 D {fD['b']:+.4f} A {fA['b']:+.4f} B {fB['b']:+.4f} {'T' if t else 'N'}")
    oka[ch] = ok
pr(f"H939a: " + ', '.join(f"{c} {'T' if oka[c] else 'N'}" for c in PCH) + f" -> {'TAK' if all(oka.values()) else 'NIE'}")
pr("=== RAPORT: aH / bH^2 (dopasowanie 3 z H, H2, H4) czesci Kv, U, A1 - A, A0 - A ===")
for ch in PCH:
    for kt, _ in KT:
        pr(f"  {ch} {kt}: " + ' | '.join(f"{lab} {f['a']:+.4f} / {f['b']:+.4f}" for lab, f in ((lab, fit3(('H', 'H2', 'H4'), ch, kt, k)) for lab, k in (('Kv', 'XK'), ('U', 'XU'), ('A1-A', 'XA1'), ('A0-A', 'XA0')))))
pr("=== RAPORT: X0 (h -> 0) przy kazdym k: dopasowanie 3 z (H2, H4, H8) i z 4 krokow (+ c h^3); E00 = granica liniowa w k ===")
for ch in PCH:
    x3, x4 = [], []
    for kt, v in KT:
        f = fit3(('H2', 'H4', 'H8'), ch, kt, 'XD'); rs = [MR[(st, ch, kt)] for st in STS]
        if f is None or any(r is None or r['short'] for r in rs): pr(f"  {ch} {kt}: brak"); continue
        c4 = np.polyfit([HS[st] for st in STS], [r['XD'] for r in rs], 3); x3.append(f['x0']); x4.append(c4[3])
        pr(f"  {ch} {kt}: X0 (3) {f['x0']:+.4f} | X0 (4) {c4[3]:+.4f} aH {c4[2]:+.4f} bH^2 {c4[1]:+.4f} cH^3 {c4[0]:+.4f}")
    if len(x3) == 3:
        ks = [v for _, v in KT]; pr(f"  {ch}: E00 (3) {np.polyfit(ks, x3, 1)[1]:+.4f} | E00 (4) {np.polyfit(ks, x4, 1)[1]:+.4f} ueV (938: p-Ps +7,746, o-Ps +7,949)"
                                    f" | nachylenie w k (4) {np.polyfit(ks, x4, 1)[0]:+.4f} | kwadratowo w k (4) {np.polyfit(ks, x4, 2)[2]:+.4f}")
pr("=== RAPORT linie: bez nowych liczb (wodor Z -2,36e-9 od Parthey 2011, F=0 / F=1 -2,55e-8 / -2,57e-8 (929); o-Ps +3,31e-7 od Fee 1993 przy H4 k 1 (930)) ===")
