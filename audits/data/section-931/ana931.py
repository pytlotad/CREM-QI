# Audit 931: rules H931b, h, f, a + report (pre-registered in prereg931.txt).  Written after the start of the runs, before the results.
# Energy of a run as ana911: D = <Eev> + mu / (2 <J_tot>^2) over the last 20 % of cycles; E_f = s^2 D in ueV (differences only).
# Baseline P / H2 / H4 from ../section-928/runs/runs928.tar.xz; K reference ../section-926/runs/runs926.tar.xz; switches X from out/runs.
import os, math, tarfile, numpy as np
D931 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D931, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D931; __file__ = os.path.join(D, 'ana931.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs')); _load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
def eng(sp, mode): return {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', f"p912_{'proton' if sp == 'H' else 'positron'}_{mode}.txt"))}
s2 = (137.0 / eng('H', 'A')['alpha_inv']) ** 2; UE = lambda x: s2 * x * HA_MHZ / HA_MHZ * HA_EV * 1e6   # Hartree-like units -> ueV with s^2
def safe(f):
    try: return f()
    except Exception: return None
f3 = lambda x, f='+.3f': 'brak' if x is None else format(x, f)
NM = {'pPs': 'F_P_P_P_pPs_n1_L1_q10_k10', 'oPs': 'F_P_P_P_oPs_n1_L1_q10_k10', 'Z': 'F_P_Q_H_Z_n1_L1_q10_k10', 'F0': 'F_P_F_H_F0_n1_L1_q10_k10', 'F1': 'F_P_F_H_F1_n1_L1_q10_k10'}
A928, A926 = {}, {}
with tarfile.open(os.path.join(D, '..', 'section-928', 'runs', 'runs928.tar.xz'), 'r|xz') as tf:
    for m in tf:
        b = os.path.basename(m.name)
        if b.endswith('.txt'): A928[b[:-4]] = tf.extractfile(m).read()
with tarfile.open(os.path.join(D, '..', 'section-926', 'runs', 'runs926.tar.xz'), 'r|xz') as tf:
    for m in tf:
        b = os.path.basename(m.name)
        if b == NM['pPs'] + '.txt': A926[b[:-4]] = tf.extractfile(m).read()
pr("=== H931b: K (F_P_P_P_pPs_n1 q 10 k 1 przy H) = archiwum 926 bajtowo ===")
kp = os.path.join(O, f"K_{NM['pPs']}.txt"); okb = os.path.exists(kp) and NM['pPs'] in A926 and open(kp, 'rb').read() == A926[NM['pPs']]
pr(f"  K: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H931b: {'TAK' if okb else 'NIE'} ({int(okb)} / 1)")
WC = ('WE', 'WB', 'WX', 'WL', 'WS', 'Wp', 'Wc', 'Wo', 'NE', 'NB', 'NX', 'NL', 'NS')
def info(ls):
    if ls is None: return None
    h, c, st = load(ls); n_ = len(c['t'])
    if n_ < 10: return dict(short=True, st=st or 'za malo cykli')
    M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; k0 = int(0.8 * n_); Jt = c['J_tot'][k0:].mean(); Ek = c['EJ'][k0:].mean()
    return dict(short=False, st=st, Ek=UE(Ek), EJ=UE(mu / (2 * Jt * Jt)), E=UE(Ek + mu / (2 * Jt * Jt)), Jt=Jt, dr=c['J_tot'][-1] - c['J_tot'][k0], ncyc=n_, H=h['H'],
                W={w: c[w][k0:].mean() for w in WC if w in c})
def arc(pre, ch): k = f"{pre}_{NM[ch]}"; return A928[k].decode().splitlines() if k in A928 else None
def out(pre, ch): p = os.path.join(O, f"{pre}_{NM[ch]}.txt"); return open(p).read().splitlines() if os.path.exists(p) else None
R = {}
for ch in NM:
    for st, pre in (('H', 'P'), ('H2', 'H2'), ('H4', 'H4')): R[('B', st, ch)] = info(arc(pre, ch))
for ch in ('pPs', 'oPs'):
    for a in ('NX', 'NL', 'NB', 'NC'): R[(a, 'H', ch)] = info(out(a, ch)); R[(a, 'H2', ch)] = info(out(a + '2', ch))
pr("=== per bieg: E_f = s^2 (<Eev> + mu / 2 J^2) [ueV], czesc Eev, czesc mu / 2 J^2, J_tot, dryf J_tot (ostatnie 20 %) ===")
for (a, st, ch), r in R.items():
    if r is None: pr(f"  {a:2s} {st:2s} {ch:3s}: brak"); continue
    if r['short']: pr(f"  {a:2s} {st:2s} {ch:3s}: {r['st']}"); continue
    pr(f"  {a:2s} {st:2s} {ch:3s}: E_f {r['E']:+.4f} | Eev {r['Ek']:+.4f} mu/2J^2 {r['EJ']:+.4f} | J_tot {r['Jt']:.9f} dryf {r['dr']:+.2e} | cykle {r['ncyc']}" + (f" | {r['st']}" if r['st'] else ''))
def dE(a, ch): return R[(a, 'H2', ch)]['E'] - R[(a, 'H', ch)]['E']
pr("=== H931h: 0 STOP w 16 biegach X ===")
xs = [k for k in R if k[0] != 'B']; bad = [k for k in xs if R[k] is None or R[k]['short'] or R[k]['st']]
okh = len(xs) == 16 and not bad; pr(f"  biegi X {len(xs)}, zle {bad if bad else 0}"); pr(f"H931h: {'TAK' if okh else 'NIE'}")
DL = {'pPs': -0.567, 'oPs': -0.566}
pr("=== H931f (GLOWNA F): |dE_f(P) - dE_lock| <= 0,3 |dE_lock| i rzad E_f (H / H2 / H4) <= 1,5 ===")
okf = {}
for ch in NM:
    e = [safe(lambda: R[('B', st, ch)]['E']) for st in ('H', 'H2', 'H4')]
    if None in e: pr(f"  {ch:3s}: brak"); okf[ch] = False; continue
    d1, d2 = e[1] - e[0], e[2] - e[1]; o = safe(lambda: math.log2(abs(d1) / abs(d2)))
    pk = [R[('B', st, ch)]['Ek'] for st in ('H', 'H2', 'H4')]; pj = [R[('B', st, ch)]['EJ'] for st in ('H', 'H2', 'H4')]
    s = f"  {ch:3s}: E_f H / H2 / H4 {e[0]:+.4f} / {e[1]:+.4f} / {e[2]:+.4f} | dE {d1:+.4f} / {d2:+.4f} rzad {f3(o, '.2f')} | czesc Eev {pk[1] - pk[0]:+.4f} / {pk[2] - pk[1]:+.4f}, czesc J {pj[1] - pj[0]:+.4f} / {pj[2] - pj[1]:+.4f}"
    if ch in DL: okf[ch] = abs(d1 - DL[ch]) <= 0.3 * abs(DL[ch]) and o is not None and o <= 1.5; s += f" | dE_lock {DL[ch]:+.3f} {'T' if okf[ch] else 'N'}"
    else: s += " (wodor, raport)"
    pr(s)
pr(f"H931f: " + ', '.join(f"{c} {'T' if okf[c] else 'N'}" for c in ('pPs', 'oPs')) + f" -> {'TAK' if okf['pPs'] and okf['oPs'] else 'NIE'}")
pr("=== H931a (GLOWNA A): dokladnie jeden przelacznik X z |dE(X)| <= 0,3 |dE_f(P)| ===")
oka = {}
for ch in ('pPs', 'oPs'):
    b = safe(lambda: dE('B', ch)); hit = []
    for a in ('NX', 'NL', 'NB', 'NC'):
        d = safe(lambda: dE(a, ch)); r = safe(lambda: d / b); ok = d is not None and b is not None and abs(d) <= 0.3 * abs(b)
        if ok: hit.append(a)
        pr(f"  {ch} {a}: E_f H / H2 {f3(safe(lambda: R[(a, 'H', ch)]['E']), '+.4f')} / {f3(safe(lambda: R[(a, 'H2', ch)]['E']), '+.4f')} | dE {f3(d, '+.4f')} (baza {f3(b, '+.4f')}, stosunek {f3(r, '+.2f')})"
           f" | czesc Eev {f3(safe(lambda: R[(a, 'H2', ch)]['Ek'] - R[(a, 'H', ch)]['Ek']), '+.4f')} czesc J {f3(safe(lambda: R[(a, 'H2', ch)]['EJ'] - R[(a, 'H', ch)]['EJ']), '+.4f')} {'<-' if ok else ''}")
    oka[ch] = len(hit) == 1; pr(f"  {ch}: trafienia {hit if hit else 'brak'} -> {'T' if oka[ch] else 'N'}")
pr(f"H931a: " + ', '.join(f"{c} {'T' if oka[c] else 'N'}" for c in ('pPs', 'oPs')) + f" -> {'TAK' if all(oka.values()) else 'NIE'}")
pr("=== RAPORT: srednie kolumn pracy W* i momentu N* (FEM) w bazie przy H / H2 / H4 ===")
for ch in NM:
    rs = [R[('B', st, ch)] for st in ('H', 'H2', 'H4')]
    if any(r is None or r['short'] for r in rs): continue
    pr(f"  {ch:3s}: " + ' | '.join(f"{w} " + '/'.join(f"{r['W'][w]:+.3e}" for r in rs) for w in WC if w in rs[0]['W']))
