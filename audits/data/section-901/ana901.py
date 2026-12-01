# Audit 901 (L1, power-free chi, CHIP 1): verdicts H901w, i, ii, iii, iv, j, s, c + report -> out/ana901.txt (H901b checked before the runs).
# Written after prereg901.txt and the launch, before any result.  Derived from ../section-898/ana898.py v2 (same definitions); T arm removed;
# H901s = hit counts only (q 300 <= q 3000 <= q 30000); new H901w (no STOP, |J_phi - n| < 1e-3 at the end of every run).
import os, glob, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True)
HA_MHZ, HA_EV = 6.579683920502e9, 27.211386245988; REF = {'H': 2466061413.187, 'P': 1233607216.4}   # Parthey 2011, Fee 1993
CHS = {'H': ('Z', 'F0', 'F1'), 'P': ('Z', 'pPs', 'oPs')}; ES = ('e3', 'e6', 'e8', 'e9')
def load(p):
    hdr = {}; rows = []; cols = None; stop = None
    for ln in open(p):
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif ln.startswith('# STOP'): stop = ln.strip()
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows) if rows else np.zeros((0, len(cols) if cols else 1)); return hdr, ({c: q[:, i] for i, c in enumerate(cols)} if cols else {}), stop
def targets(n): return [l + 0.5 for l in range(n)]
def summ(p):
    name = os.path.basename(p)[:-4]; tok = name.split('_'); arm, sp, ch, n, et = tok[0], tok[1], tok[2], int(tok[3][1:]), tok[4]
    ex = tok[5] if len(tok) > 5 else ''; k = {'k05': 0.5, 'k20': 2.0}.get(ex, 1.0); q = int(ex[1:]) if ex.startswith('q') else 3000
    h, c, stop = load(p); r = dict(name=name, arm=arm, sp=sp, ch=ch, n=n, et=et, k=k, q=q, stop=stop, ncyc=len(c['t']) if 't' in c else 0)
    if r['ncyc'] < 10: r.update(ok=False, lock=False, hit=False, Lk=float('nan'), tw=float('inf'), r0=float('nan'), Jk=float('nan'), drJ=float('nan'), Lt=float('nan'), tend=0.0); return r
    mu = h['M1'] * h['M2'] / (h['M1'] + h['M2']); N = r['ncyc']; k0 = int(0.8 * N)
    Jp = c['J_tot'] - (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / (2 * math.pi); Lc = c['L']; Jt = c['J_tot'][k0:].mean()
    drJ = Jp[int(0.9 * N):].mean() - Jp[int(0.7 * N):k0].mean(); drL = Lc[int(0.9 * N):].mean() - Lc[int(0.7 * N):k0].mean()
    Lk = Lc[k0:].mean(); T = targets(n); Lt = min(T, key=lambda x: abs(x - Lk)); lock = abs(drJ) < 1e-6 and abs(drL) < 1e-6
    hit = lock and abs(Lk - Lt) < 0.01; far = np.nonzero(np.abs(Lc - Lt) >= 0.01)[0]; iw = 0 if len(far) == 0 else far[-1] + 1
    tw = c['t'][iw] if iw < N else float('inf'); Ek = c['E'][k0:].mean(); n10 = max(2, N // 10)
    r0 = (Lc[n10 - 1] - Lc[0]) / (c['t'][n10 - 1] - c['t'][0])
    r.update(ok=True, mu=mu, Jk=Jp[k0:].mean(), Jt=Jt, Lk=Lk, Jr=c['Jr'][k0:].mean(), nT=c['nT'][k0:].mean(), drJ=drJ, drL=drL, lock=lock, hit=hit, Lt=Lt,
             tw=tw, tend=c['t'][-1], Ek=Ek, D=Ek + mu / (2 * Jt * Jt), L0=float(h['N0']) * math.sqrt(1 - float(h['E0']) ** 2), r0=r0)
    return r
R = {}
for p in sorted(glob.glob(os.path.join(O, '*.txt'))): r = summ(p); R[r['name']] = r
def tag(r): return 'T' if r['hit'] else ('b' if r['lock'] else '-')
pr(f"=== wszystkie biegi ({len(R)}) ===")
for kk in sorted(R):
    r = R[kk]
    if not r['ok']: pr(f"  {kk:22s} BRAK DANYCH (cykle {r['ncyc']}) {r['stop'] or ''}"); continue
    pr(f"  {kk:22s} q {r['q']:+6d} J_phi-n {r['Jk'] - r['n']:+.3e} dryf {r['drJ']:+.1e} | L0 {r['L0']:.4f} -> L_k {r['Lk']:.6f} (cel {r['Lt']:.1f}, {r['Lk'] - r['Lt']:+.2e}) dryf {r['drL']:+.1e}"
       f" tempo0 {r['r0']:+.2e} | J_r {r['Jr']:.5f} nT {r['nT']:.2f} | {'TRAF' if r['hit'] else ('BLOK' if r['lock'] else '----')} t_w {r['tw']:.0f} | E_k {r['Ek']:.10f} D {r['D']:+.3e} | t_k {r['tend']:.0f} {r['stop'] or ''}")
def get(a, sp, ch, n, e, ex=''): return R.get(f"{a}_{sp}_{ch}_n{n}_{e}" + (f"_{ex}" if ex else ''))
pr("=== H901w: brak STOP i |J_phi - n| < 1e-3 na koncu kazdego biegu (A, Q, C, E) ===")
bw = [r for r in R.values() if r['stop'] or not r['ok'] or not abs(r['Jk'] - r['n']) < 1e-3]; okw = len(R) == 108 and not bw
pr(f"  biegi {len(R)}, STOP {sum(1 for r in R.values() if r['stop'])}, max |J_phi - n| {max((abs(r['Jk'] - r['n']) for r in R.values() if r['ok']), default=float('nan')):.2e}"
   + (f"; zle: {', '.join(r['name'] + ' ' + (r['stop'] or '') for r in bw)}" if bw else ''))
pr(f"H901w: {'TAK' if okw else 'NIE'}")
pr("=== histogram L_k (biegi zablokowane, zaokraglone do 1/4) ===")
for a in ('A', 'Q', 'C', 'E'):
    v = [r['Lk'] for r in R.values() if r['arm'] == a and r['ok'] and r['lock']]; un = sum(1 for r in R.values() if r['arm'] == a and not r['lock'])
    hist = {}
    for x in v: b = round(x * 4) / 4; hist[b] = hist.get(b, 0) + 1
    pr(f"  {a}: zablokowane {len(v)}, bez blokady {un}; {dict(sorted(hist.items()))}")
pr("=== H901i (GLOWNA I): ramie A (q 3000), trafienia >= 90 % i TEND >= 4 t_w ===")
oki = True
for sp in ('H', 'P'):
    for ch in CHS[sp]:
        rs = [x for x in (get('A', sp, ch, n, e) for n in ((1, 2, 3) if ch == 'Z' else (1, 2)) for e in ES) if x]
        good = [r for r in rs if r['hit'] and r['tend'] >= 4 * r['tw'] and not r['stop']]; need = math.ceil(0.9 * len(rs)); g = len(good) >= need and len(rs) > 0; oki &= g
        pr(f"  {sp} {ch:3s}: trafienia {sum(r['hit'] for r in rs)}/{len(rs)}, z TEND >= 4 t_w {len(good)} (wymagane {need}) {'T' if g else 'N'}  [{' '.join(f'n{r['n']}{r['et']}:{tag(r)}' + (f'({r['tw']:.0f})' if r['hit'] else f'({r['Lk']:.3f})') for r in rs)}]")
pr(f"H901i: {'TAK' if oki else 'NIE'}")
pr("=== H901ii: zablokowane L_k w zbiorze l + 1/2 (A, Q, C, E) ===")
rs = [r for r in R.values() if r['ok'] and r['lock']]; bad = [r for r in rs if abs(r['Lk'] - r['Lt']) >= 0.01]; okii = len(rs) > 0 and not bad
pr(f"  zablokowane {len(rs)}, poza zbiorem {len(bad)}" + (f"  ({', '.join(f'{r['name']} {r['Lk']:.4f}' for r in bad)})" if bad else ''))
pr(f"H901ii: {'TAK' if okii else 'NIE'}")
pr("=== H901iii: A, n = 1, L = 1/2 bez STOP i TEND >= 4 t_w ===")
okiii = True
for sp in ('H', 'P'):
    for ch in CHS[sp]:
        rs = [x for x in (get('A', sp, ch, 1, e) for e in ES) if x]; hs = [r for r in rs if r['hit']]; good = [r for r in hs if not r['stop'] and r['tend'] >= 4 * r['tw']]
        g = len(hs) > 0 and len(good) == len(hs); okiii &= g; st = [r['name'] for r in rs if r['stop']]
        pr(f"  {sp} {ch:3s}: trafione {len(hs)}, dobre {len(good)} {'T' if g else 'N'}  t_w {', '.join(f'{r['tw']:.0f}' for r in hs)}  STOP {st if st else 'brak'}")
pr(f"H901iii: {'TAK' if okiii else 'NIE'}")
pr("=== H901iv: energia przy kappa -> 0 (E + A, Z, q 3000) ===")
okiv = True; nser = {'H': 0, 'P': 0}; E0S = {}
for sp in ('H', 'P'):
    for n in (1, 2):
        for e in ('e3', 'e9'):
            rs = [get('E', sp, 'Z', n, e, 'k05'), get('A', sp, 'Z', n, e), get('E', sp, 'Z', n, e, 'k20')]
            if any(r is None or not r['ok'] for r in rs): pr(f"  {sp} n{n} {e}: brak danych"); continue
            if not all(r['hit'] for r in rs) or len({r['Lt'] for r in rs}) != 1:
                pr(f"  {sp} n{n} {e}: bez serii (trafienia {''.join(tag(r) for r in rs)}, L {', '.join(f'{r['Lk']:.4f}' for r in rs)})"); continue
            x = np.array([0.5, 1.0, 2.0]); y = np.array([r['D'] for r in rs]); ye = np.array([r['Ek'] for r in rs]); b, R0 = np.polyfit(x, y, 1); be, E0 = np.polyfit(x, ye, 1)
            res = np.max(np.abs(y - (R0 + b * x))); mu = rs[0]['mu']; EB = -mu / (2 * n * n); g = abs(R0) < 1e-8 and abs(E0 - EB) / abs(EB) < 1e-4; okiv &= g; nser[sp] += 1
            E0S.setdefault((sp, n, rs[0]['Lt']), []).append(E0)
            pr(f"  {sp} n{n} {e}: L {rs[1]['Lk']:.5f} D(k) {', '.join(f'{v:+.3e}' for v in y)} reszta {res:.1e} R0 {R0:+.2e} | E0 {E0:.10f} (E0 - Bohr) / |Bohr| {(E0 - EB) / abs(EB):+.2e} {'T' if g else 'N'}")
okiv &= nser['H'] > 0 and nser['P'] > 0; pr(f"H901iv (serie wodor {nser['H']}, Ps {nser['P']}): {'TAK' if okiv else 'NIE'}")
for (sp, n, Lt), v in sorted(E0S.items()): pr(f"  E0 {sp} n {n} L {Lt}: {', '.join(f'{x:.10f}' for x in v)}")
pr("=== H901j: |J_phi - n| < 1e-3 w kazdym trafieniu (A, Q, C, E) ===")
hs = [r for r in R.values() if r['arm'] in 'AQCE' and r['hit']]; bad = [r for r in hs if abs(r['Jk'] - r['n']) >= 1e-3]; okj = len(hs) > 0 and not bad
pr(f"  trafien {len(hs)}, max |J_phi - n| {max((abs(r['Jk'] - r['n']) for r in hs), default=0):.2e}, zle {len(bad)}" + (f" ({', '.join(r['name'] for r in bad)})" if bad else ''))
for a in 'AQCE':
    v = [abs(r['Jk'] - r['n']) for r in R.values() if r['arm'] == a and r['ok']]
    if v: pr(f"    {a}: wszystkie biegi max |J_phi - n| {max(v):.2e}, max |dryf J| {max(abs(r['drJ']) for r in R.values() if r['arm'] == a and r['ok']):.1e}")
pr(f"H901j: {'TAK' if okj else 'NIE'}")
pr("=== H901s: skala z q (Z; q 300 / 3000 / 30000) ===")
oks = True
for sp in ('H', 'P'):
    cnt = {}; ratios = []
    for q, f in ((300, lambda n, e: get('Q', sp, 'Z', n, e, 'q300')), (3000, lambda n, e: get('A', sp, 'Z', n, e)), (30000, lambda n, e: get('Q', sp, 'Z', n, e, 'q30000'))):
        cnt[q] = sum(1 for n in (1, 2) for e in ES if (f(n, e) or {}).get('hit'))
    for n in (1, 2):
        for e in ES:
            a, b, c3 = get('Q', sp, 'Z', n, e, 'q300'), get('A', sp, 'Z', n, e), get('Q', sp, 'Z', n, e, 'q30000')
            pr(f"  {sp} n{n} {e}: " + ' | '.join(f"q {q}: {tag(r)} L {r['Lk']:.4f} t_w {r['tw']:.0f} tempo0 {r['r0']:+.2e}" if r and r['ok'] else f"q {q}: brak" for q, r in ((300, a), (3000, b), (30000, c3))))
            if b and c3 and b['hit'] and c3['hit']: ratios.append(c3['tw'] / b['tw'] if b['tw'] > 0 else float('nan'))
    gr = sum(1 for x in ratios if 0.05 <= x <= 0.2); g = cnt[300] <= cnt[3000] <= cnt[30000]; oks &= g
    pr(f"  {sp}: trafienia q 300 / 3000 / 30000 = {cnt[300]} / {cnt[3000]} / {cnt[30000]};  t_w(30000) / t_w(3000): {', '.join(f'{x:.3f}' for x in ratios)} ({gr}/{len(ratios)} w [0,05; 0,2], raport) {'T' if g else 'N'}")
pr(f"H901s: {'TAK' if oks else 'NIE'}")
pr("=== H901c: ramie C (e 0,1, q 3000), trafienia 4 / 4 ===")
rs = [x for x in (get('C', sp, 'Z', n, 'e1') for sp in ('H', 'P') for n in (1, 2)) if x]; okc = len(rs) == 4 and all(r['hit'] for r in rs)
pr(f"  [{' '.join(f'{r['name']}:{tag(r)}(L {r['Lk']:.4f}, t_w {r['tw']:.0f}, tempo0 {r['r0']:+.1e})' for r in rs)}]")
pr(f"H901c: {'TAK' if okc else 'NIE'}")
pr("=== linie i odstepy (ramie A, q 3000, k 1; srednie E_k z trafien o tym samym (n, L), bez ekstrapolacji) ===")
LN = {}
for sp in ('H', 'P'):
    for ch in CHS[sp]:
        st = {}
        for n in (1, 2):
            for e in ES:
                r = get('A', sp, ch, n, e)
                if r and r['hit']: st.setdefault((n, r['Lt']), []).append(r['Ek'])
        lv = {kk: np.mean(v) for kk, v in st.items()}; pr(f"  {sp} {ch:3s}: poziomy {', '.join(f'(n {a}, L {b}) {lv[(a, b)]:.10f} [{len(st[(a, b)])}]' for a, b in sorted(lv))}")
        if (2, 0.5) in lv and (2, 1.5) in lv:
            d = lv[(2, 0.5)] - lv[(2, 1.5)]; pr(f"        (2, 1/2) - (2, 3/2): {d * HA_MHZ:+,.1f} MHz = {d * HA_EV * 1e6:+.2f} ueV" + (f" = {299792458 / abs(d * HA_MHZ * 1e6) * 1e9:.4e} nm" if d != 0 else ''))
        if (1, 0.5) in lv and (2, 0.5) in lv:
            e = lv[(2, 0.5)] - lv[(1, 0.5)]; m = e * HA_MHZ; ref = REF[sp]; LN[(sp, ch)] = m
            pr(f"        linia (1, 1/2) -> (2, 1/2): {m:,.1f} MHz = {299792458 / (m * 1e6) * 1e9:.4f} nm = {e * HA_EV:.6f} eV, wobec 1S-2S {(m - ref) / ref:+.4e} = {(m - ref) / HA_MHZ * HA_EV * 1e6:+.1f} ueV")
if ('H', 'F0') in LN and ('H', 'F1') in LN: pr(f"  wodor F=1 - F=0 {LN[('H', 'F1')] - LN[('H', 'F0')]:+.1f} MHz (pomiar -1242,85)")
if ('P', 'pPs') in LN and ('P', 'oPs') in LN: pr(f"  Ps o-Ps - p-Ps {LN[('P', 'oPs')] - LN[('P', 'pPs')]:+.1f} MHz")
