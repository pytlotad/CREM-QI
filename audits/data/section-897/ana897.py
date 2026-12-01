# Audit 897 (L1): second clock phase -- verdicts H897i, ii, iii, iv, t + report -> out/ana897.txt.
# Written after prereg897.txt and the launch, before any result.
import os, glob, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
HA_MHZ, HA_EV = 6.579683920502e9, 27.211386245988; REF = {'H': 2466061413.187, 'P': 1233607216.4}   # Parthey 2011, Fee 1993
CHS = {'H': ('Z', 'F0', 'F1'), 'P': ('Z', 'pPs', 'oPs')}; ES = ('e0', 'e3', 'e6', 'e8', 'e9')
def load(p):
    hdr = {}; rows = []; cols = None; stop = None
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif ln.startswith('# STOP'): stop = ln.strip()
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows) if rows else np.zeros((0, len(cols))); return hdr, {c: q[:, i] for i, c in enumerate(cols)}, stop
def targets(mas, n): return [l + 0.5 for l in range(n)] if mas else [float(l + 1) for l in range(n)]
def summ(p):
    name = os.path.basename(p)[:-4]; tok = name.split('_'); arm, sp, ch, n, et = tok[0], tok[1], tok[2], int(tok[3][1:]), tok[4]
    k = {'k05': 0.5, 'k20': 2.0}.get(tok[5], 1.0) if len(tok) > 5 else 1.0; mas = 0 if arm == 'B' else 1
    h, c, stop = load(p); r = dict(name=name, arm=arm, sp=sp, ch=ch, n=n, et=et, k=k, mas=mas, stop=stop, ncyc=len(c['t']) if 't' in c else 0)
    if r['ncyc'] < 10: r.update(ok=False, lock=False, hit=False); return r
    mu = h['M1'] * h['M2'] / (h['M1'] + h['M2']); N = r['ncyc']; k0 = int(0.8 * N)
    Jp = c['J_tot'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / (2 * math.pi); Lc = c['L']; Jt = c['J_tot'][k0:].mean()
    drJ = Jp[int(0.9 * N):].mean() - Jp[int(0.7 * N):k0].mean(); drL = Lc[int(0.9 * N):].mean() - Lc[int(0.7 * N):k0].mean()
    Lk = Lc[k0:].mean(); T = targets(mas, n); Lt = min(T, key=lambda x: abs(x - Lk)); lock = abs(drJ) < 1e-6 and abs(drL) < 1e-6
    hit = lock and abs(Lk - Lt) < 0.01; far = np.nonzero(np.abs(Lc - Lt) >= 0.01)[0]; iw = 0 if len(far) == 0 else far[-1] + 1
    tw = c['t'][iw] if iw < N else float('inf'); Ek = c['E'][k0:].mean()
    r.update(ok=True, mu=mu, Jk=Jp[k0:].mean(), Jt=Jt, Lk=Lk, Jr=c['Jr'][k0:].mean(), nT=c['nT'][k0:].mean(), drJ=drJ, drL=drL, lock=lock, hit=hit, Lt=Lt,
             tw=tw, tend=c['t'][-1], Ek=Ek, D=Ek + mu / (2 * Jt * Jt), L0=n * math.sqrt(1 - float(h['E0']) ** 2))
    return r
R = {}
for p in sorted(glob.glob(os.path.join(O, '*.txt'))): r = summ(p); R[r['name']] = r
pr(f"=== wszystkie biegi ({len(R)}) ===")
for k in sorted(R):
    r = R[k]
    if not r['ok']: pr(f"  {k:22s} BRAK DANYCH (cykle {r['ncyc']}) {r['stop'] or ''}"); continue
    pr(f"  {k:22s} J_phi-n {r['Jk'] - r['n']:+.3e} dryf {r['drJ']:+.1e} | L0 {r['L0']:.4f} -> L_k {r['Lk']:.6f} (cel {r['Lt']:.1f}, {r['Lk'] - r['Lt']:+.2e}) dryf {r['drL']:+.1e} | J_r {r['Jr']:.6f} nT {r['nT']:.2f}"
       f" | {'TRAF' if r['hit'] else ('BLOK' if r['lock'] else '----')} t_w {r['tw']:.0f} | E_k {r['Ek']:.10f} D {r['D']:+.3e} | t_k {r['tend']:.0f} {r['stop'] or ''}")
def arm(a, sp, ch, ns=(1, 2)): return [R[f"{a}_{sp}_{ch}_n{n}_{e}"] for n in ns for e in ES if f"{a}_{sp}_{ch}_n{n}_{e}" in R]
pr("=== histogram L_k (biegi zablokowane) ===")
for a in ('A', 'B', 'T'):
    v = [r['Lk'] for r in R.values() if r['arm'] == a and r['ok'] and r['lock']]; un = [r for r in R.values() if r['arm'] == a and r['ok'] and not r['lock']]
    hist = {}
    for x in v: b = round(x * 2) / 2; hist[b] = hist.get(b, 0) + 1
    pr(f"  {a}: zablokowane {len(v)}, bez blokady {len(un)}; L zaokr. do 1/2: {dict(sorted(hist.items()))}")
pr("=== H897i (GLOWNA I): ramie A, trafienia >= 90 % ===")
oki = True
for sp in ('H', 'P'):
    for ch in CHS[sp]:
        rs = arm('A', sp, ch, (1, 2, 3) if ch == 'Z' else (1, 2)); nh = sum(r['hit'] for r in rs); need = math.ceil(0.9 * len(rs)); g = nh >= need and len(rs) > 0; oki &= g
        pr(f"  {sp} {ch:3s}: trafienia {nh}/{len(rs)} (wymagane {need}) {'T' if g else 'N'}  [{' '.join(r['et'] + 'n' + str(r['n']) + ':' + ('T' if r['hit'] else ('b' if r['lock'] else '-')) for r in rs)}]")
pr(f"H897i: {'TAK' if oki else 'NIE'}")
pr("=== H897ii: zablokowane L_k w zbiorze (A, T: l + 1/2; B: l + 1) ===")
okii = True
for a in ('A', 'T', 'B'):
    rs = [r for r in R.values() if r['arm'] == a and r['ok'] and r['lock']]; bad = [r for r in rs if abs(r['Lk'] - r['Lt']) >= 0.01]
    g = len(rs) > 0 and not bad; okii &= g
    pr(f"  {a}: zablokowane {len(rs)}, poza zbiorem {len(bad)} {'T' if g else 'N'}" + (f"  ({', '.join(f'{r['name']} {r['Lk']:.4f}' for r in bad[:12])})" if bad else ''))
pr(f"H897ii: {'TAK' if okii else 'NIE'}")
pr("=== H897iii: A, n = 1, L = 1/2 bez spadku przez >= 4 t_w ===")
okiii = True
for sp in ('H', 'P'):
    for ch in CHS[sp]:
        rs = arm('A', sp, ch, (1,)); hs = [r for r in rs if r['hit'] and r['Lt'] == 0.5]; good = [r for r in hs if not r['stop'] and r['tend'] >= 4 * r['tw']]
        g = len(hs) > 0 and len(good) == len(hs); okiii &= g; st = [r['name'] for r in rs if r['stop']]
        pr(f"  {sp} {ch:3s}: trafione L 1/2 {len(hs)}, z TEND >= 4 t_w i bez STOP {len(good)} {'T' if g else 'N'}  t_w {', '.join(f'{r['tw']:.0f}' for r in hs)}  STOP n = 1: {st if st else 'brak'}")
pr(f"H897iii: {'TAK' if okiii else 'NIE'}")
pr("=== H897iv: energia przy kappa -> 0 (serie Z trafione przy k 0,5 / 1 / 2) ===")
okiv = True; nser = 0; E0S = {}
for sp in ('H', 'P'):
    for n in (1, 2):
        for e in ES:
            rs = [R.get(f"E_{sp}_Z_n{n}_{e}_k05"), R.get(f"A_{sp}_Z_n{n}_{e}"), R.get(f"E_{sp}_Z_n{n}_{e}_k20")]
            if any(r is None or not r['ok'] for r in rs): continue
            if not all(r['hit'] for r in rs) or len({r['Lt'] for r in rs}) != 1:
                pr(f"  {sp} n{n} {e}: bez serii (trafienia {''.join('T' if r['hit'] else '-' for r in rs)}, L {', '.join(f'{r['Lk']:.4f}' for r in rs)})"); continue
            x = np.array([0.5, 1.0, 2.0]); y = np.array([r['D'] for r in rs]); ye = np.array([r['Ek'] for r in rs]); b, R0 = np.polyfit(x, y, 1); be, E0 = np.polyfit(x, ye, 1)
            mu = rs[0]['mu']; EB = -mu / (2 * n * n); g = abs(R0) < 1e-8 and abs(E0 - EB) / abs(EB) < 1e-4; okiv &= g; nser += 1; E0S.setdefault((sp, n, rs[0]['Lt']), []).append(E0)
            pr(f"  {sp} n{n} {e}: L {rs[1]['Lk']:.5f} D(k) {', '.join(f'{v:+.3e}' for v in y)} R0 {R0:+.2e} | E0 {E0:.10f} (E0 - Bohr(n)) / |Bohr| {(E0 - EB) / abs(EB):+.2e} {'T' if g else 'N'}")
okiv &= nser > 0; pr(f"H897iv ({nser} serii): {'TAK' if okiv else 'NIE'}")
for (sp, n, Lt), v in sorted(E0S.items()): pr(f"  E0 {sp} n {n} L {Lt}: {', '.join(f'{x:.10f}' for x in v)}")
pr("=== H897t: ramie T (zegar katowy), trafienia >= 90 % ===")
okt = True
for sp in ('H', 'P'):
    rs = arm('T', sp, 'Z'); nh = sum(r['hit'] for r in rs); g = nh >= math.ceil(0.9 * len(rs)) and len(rs) > 0; okt &= g
    pr(f"  {sp} Z: trafienia {nh}/{len(rs)} {'T' if g else 'N'}  [{' '.join(r['et'] + 'n' + str(r['n']) + ':' + ('T' if r['hit'] else ('b' if r['lock'] else '-')) + f'({r['Lk']:.3f})' for r in rs)}]")
pr(f"H897t: {'TAK' if okt else 'NIE'}")
pr("=== ramie B (kontrola Maslova): trafienia ===")
for sp in ('H', 'P'):
    for ch in CHS[sp]:
        rs = arm('B', sp, ch); pr(f"  {sp} {ch:3s}: trafienia {sum(r['hit'] for r in rs)}/{len(rs)}  [{' '.join(r['et'] + 'n' + str(r['n']) + ':' + ('T' if r['hit'] else ('b' if r['lock'] else '-')) + f'({r['Lk']:.3f})' for r in rs)}]")
pr("=== linie i odstepy (ramie A, k 1, srednie z trafien o tym samym (n, L), E_k bez ekstrapolacji) ===")
LN = {}
for sp in ('H', 'P'):
    for ch in CHS[sp]:
        st = {}
        for r in arm('A', sp, ch):
            if r['hit']: st.setdefault((r['n'], r['Lt']), []).append(r['Ek'])
        lv = {kk: np.mean(v) for kk, v in st.items()}; pr(f"  {sp} {ch:3s}: poziomy {', '.join(f'(n {a}, L {b}) {lv[(a, b)]:.10f} [{len(st[(a, b)])}]' for a, b in sorted(lv))}")
        if (2, 0.5) in lv and (2, 1.5) in lv:
            d = lv[(2, 0.5)] - lv[(2, 1.5)]; pr(f"        2S (L 1/2) - 2P (L 3/2): {d * HA_MHZ:+,.1f} MHz = {d * HA_EV * 1e6:+.2f} ueV" + (f" = {299792458 / abs(d * HA_MHZ * 1e6) * 1e9:.4e} nm" if d != 0 else ''))
        if (1, 0.5) in lv and (2, 0.5) in lv:
            e = lv[(2, 0.5)] - lv[(1, 0.5)]; m = e * HA_MHZ; ref = REF[sp]; LN[(sp, ch)] = m
            pr(f"        linia (1, 1/2) -> (2, 1/2): {m:,.1f} MHz = {299792458 / (m * 1e6) * 1e9:.4f} nm = {e * HA_EV:.6f} eV, wobec 1S-2S {(m - ref) / ref:+.4e} = {(m - ref) / HA_MHZ * HA_EV * 1e6:+.1f} ueV")
if ('H', 'F0') in LN and ('H', 'F1') in LN: pr(f"  wodor F=1 - F=0 {LN[('H', 'F1')] - LN[('H', 'F0')]:+.1f} MHz (pomiar -1242,85)")
if ('P', 'pPs') in LN and ('P', 'oPs') in LN: pr(f"  Ps o-Ps - p-Ps {LN[('P', 'oPs')] - LN[('P', 'pPs')]:+.1f} MHz")
