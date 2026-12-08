# Audit 937: rules H937b, h, r, p + report (pre-registered in prereg937.txt, POPRAWKA 1).  Written after the start of the runs, before the results.
# Arms: K (control), P (PHB 1, Ps p-Ps / o-Ps k 0.5 / 1 / 2 at H and H2), W (PHB 1, hydrogen Z / F=0 / F=1 k 1 at H and H2).
# Baseline H = archive 923, H2 / H4 = archive 929.  R0 = k -> 0 limit of D (ana911 meas / serq, Eev column); Dr = D - R_ref(mu, M, C, <J_tot>, <L>) (ph931).
import os, math, tarfile, numpy as np
D937 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D937, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D937; __file__ = os.path.join(D, 'ana937.py')
O = os.environ.get('ANA_O', os.path.join(D, 'out', 'runs')); _load = load
def load(lines):
    h, c, st = _load(lines)
    if 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
def eng(sp, mode): return {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', f"p912_{'proton' if sp == 'H' else 'positron'}_{mode}.txt"))}
s2 = (137.0 / eng('H', 'A')['alpha_inv']) ** 2; UE = lambda x: s2 * x * HA_EV * 1e6
PCH = ('pPs', 'oPs'); HCH = {'Z': 'P_Q_H_Z', 'F0': 'P_F_H_F0', 'F1': 'P_F_H_F1'}; KT = (('k05', 0.5), ('k10', 1.0), ('k20', 2.0))
nmof = lambda ch, kt: (HCH[ch] if ch in HCH else f"P_P_P_{ch}") + f"_n1_L1_q10_{kt}"
def safe(f):
    try: return f()
    except Exception: return None
f4 = lambda x, f='+.4f': 'brak' if x is None else format(x, f)
A = {}   # (st, nm) -> bytes; st H (923), H2 / H4 (929)
for sec, parts in (('923', ('runs923_1.tar.xz', 'runs923_2.tar.xz')), ('929', ('runs929_1.tar.xz', 'runs929_2.tar.xz'))):
    for part in parts:
        with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', part), 'r|xz') as tf:
            for m in tf:
                b = os.path.basename(m.name)
                if not (b.endswith('.txt') and '_n1_L1_q10_' in b): continue
                if sec == '923' and (b.startswith('P_P_P_') or b.startswith('P_Q_H_') or b.startswith('P_F_H_')): A[('H', b[:-4])] = tf.extractfile(m).read()
                if sec == '929' and b[:3] in ('H2_', 'H4_'): A[(b[:2], b[3:-4])] = tf.extractfile(m).read()
def arc(st, nm): v = A.get((st, nm)); return v.decode().splitlines() if v is not None else None
def outp(st, nm): return os.path.join(O, f"{'W' if nm[:4] in ('P_Q_', 'P_F_') else 'P'}{'2' if st == 'H2' else ''}_{nm}.txt")
pr("=== H937b: K (P_P_P_pPs_n1 q 10 k 1 przy H, bez PHB) = archiwum 923 bajtowo ===")
kn = nmof('pPs', 'k10'); kp = os.path.join(O, f"K_{kn}.txt"); okb = os.path.exists(kp) and ('H', kn) in A and open(kp, 'rb').read() == A[('H', kn)]
pr(f"  K: {'IDENT' if okb else 'ROZNE / brak'}"); pr(f"H937b: {'TAK' if okb else 'NIE'} ({int(okb)} / 1)")
RUNS = [(st, nmof(ch, kt)) for st in ('H', 'H2') for ch in PCH for kt, _ in KT] + [(st, nmof(ch, 'k10')) for st in ('H', 'H2') for ch in HCH]
NQ = (('WE', 1), ('Wp', 2), ('NE', 4), ('Np', 5), ('Nc', 6))   # FEM column name, index in the 7-tuple of a bin
def phb(path):
    cols = None; rows = {}; ph = {}
    for l in open(path):
        if l.startswith('# k t'): cols = l.split()[1:]
        elif l.startswith('# 937 ') and l.split()[2] != 'PHB': v = l.split(); ph[int(v[2])] = np.array([float(x) for x in v[3:]])
        elif not l.startswith('#') and l.strip(): v = l.split(); rows[int(v[0])] = [float(x) for x in v]
    return cols, rows, ph
pr("=== H937h: biegi PHB bez linii '# 937' = archiwum bajtowo (18); suma przedzialow = pelna suma FEM (1e-9) i kolumna FEM (1e-5) ===")
okh = True; BINS = {}
for st, nm in RUNS:
    p = outp(st, nm)
    if not os.path.exists(p) or (st, nm) not in A: pr(f"  {st:2s} {nm}: brak"); okh = False; continue
    raw = open(p, 'rb').read(); flt = b''.join(l for l in raw.splitlines(keepends=True) if not l.startswith(b'# 937')); ident = flt == A[(st, nm)]
    cols, rows, ph = phb(p); e1 = e2 = 0.0; miss = 0
    for k, r in rows.items():
        if k not in ph: miss += 1; continue
        B = ph[k][:56].reshape(8, 7); tot = ph[k][56:]
        for j, (cn, bi) in enumerate(NQ):
            s = B[:, bi].sum(); e1 = max(e1, abs(s - tot[j]) / (np.abs(B[:, bi]).sum() + 1e-15)); col = r[cols.index(cn)]; e2 = max(e2, abs(s - col) / (abs(col) + 1e-15))
    ok = ident and miss == 0 and len(rows) > 0 and e1 <= 1e-9 and e2 <= 1e-5; okh &= ok; BINS[(st, nm)] = (cols, rows, ph)
    pr(f"  {st:2s} {nm}: {'IDENT' if ident else 'ROZNE'} | cykle {len(rows)} bez '# 937' {miss} | max wzgl. do pelnej sumy {e1:.1e}, do kolumny {e2:.1e} {'T' if ok else 'N'}")
pr(f"H937h: {'TAK' if okh else 'NIE'} ({sum(1 for k in RUNS if k in BINS)} / 18)")
Fc = eng('P', 'B')['F_n1_L1']
def mrun(ls, k):
    if ls is None: return None
    r = meas('x', ls, 1, 0.5, k)
    if 'Ek' not in r: return None
    r['Dr'] = r['D'] - Rref(r['mu'], r['M'], r['C'], r['Jt'], r['Lk']); r['pos'] = Rref(r['mu'], r['M'], r['C'], r['Jt'], r['Lk']) - Rref(r['mu'], r['M'], r['C'], 1.0, 0.5); return r
def k0(rs, key): return np.polyfit([r['k'] for r in rs], [r[key] for r in rs], 1)[1]
pr("=== H937r (GLOWNA R, archiwa 923 / 929): dE_r = s^2 (Rr0(H2) - Rr0(H)), Dr = D - R_ref(<J_tot>, <L>); |dE_r| <= 0,3 |dE(baza)| ===")
okr = {}; MR = {}
for ch in list(PCH) + list(HCH):
    for st in ('H', 'H2'): MR[(st, ch)] = [mrun(arc(st, nmof(ch, kt)), v) for kt, v in KT]
    rH, r2 = MR[('H', ch)], MR[('H2', ch)]
    if any(x is None for x in rH + r2): pr(f"  {ch}: brak"); okr[ch] = False; continue
    sq = serq(rH), serq(r2); dE = UE(sq[1]['R0'] - sq[0]['R0']); dEr = UE(k0(r2, 'Dr') - k0(rH, 'Dr')); dpos = UE(k0(r2, 'pos') - k0(rH, 'pos'))
    s = (f"  {ch:3s}: dE(baza) {dE:+.4f} | dE_r {dEr:+.4f} ({f4(safe(lambda: dEr / dE), '+.3f')} dE) | czesc polozenia s^2 d[R_ref(J, L) - R_ref(1, 1/2)] {dpos:+.4f} ueV"
         f" | J_tot (k -> 0) H / H2 {k0(rH, 'Jt'):.7f} / {k0(r2, 'Jt'):.7f}, L {k0(rH, 'Lk'):.7f} / {k0(r2, 'Lk'):.7f} | trzymanie {'T' if sq[0]['held'] and sq[1]['held'] else 'N'}")
    if ch in PCH: okr[ch] = abs(dEr) <= 0.3 * abs(dE); s += f" -> {'T' if okr[ch] else 'N'}"
    else: s += ' (wodor, raport)'
    pr(s)
pr(f"H937r (GLOWNA R): " + ', '.join(f"{c} {'T' if okr[c] else 'N'}" for c in PCH) + f" -> {'TAK' if all(okr[c] for c in PCH) else 'NIE'}")
pr("=== RAPORT: Dr (k 1, bez granicy k) przy H / H2 / H4 [ueV, s^2 Dr], roznice i rzad; poziom przy J = 1 (Ps, k -> 0) ===")
for ch in list(PCH) + list(HCH):
    e = [safe(lambda: UE(mrun(arc(st, nmof(ch, 'k10')), 1.0)['Dr'])) for st in ('H', 'H2', 'H4')]
    if None in e: pr(f"  {ch:3s}: brak"); continue
    d1, d2 = e[1] - e[0], e[2] - e[1]
    pr(f"  {ch:3s}: Dr H / H2 / H4 {e[0]:+.4f} / {e[1]:+.4f} / {e[2]:+.4f} | roznice {d1:+.4f} / {d2:+.4f} rzad {f4(safe(lambda: math.log2(abs(d1) / abs(d2))), '.2f')}")
for ch in PCH:
    EJ1 = {st: UE(serq(MR[(st, ch)])['R0'] - k0(MR[(st, ch)], 'pos')) - Fc / HA_MHZ * HA_EV * 1e6 for st in ('H', 'H2')}; E0 = {st: UE(serq(MR[(st, ch)])['R0']) - Fc / HA_MHZ * HA_EV * 1e6 for st in ('H', 'H2')}
    pr(f"  {ch}: poziom przy J = 1 (E - s^2 pos, k -> 0) H / H2 {EJ1['H']:+.4f} / {EJ1['H2']:+.4f} ueV (roznica {EJ1['H2'] - EJ1['H']:+.4f}); E bazy H / H2 {E0['H']:+.4f} / {E0['H2']:+.4f}; s^2 pos H / H2 "
       f"{UE(k0(MR[('H', ch)], 'pos')):+.4f} / {UE(k0(MR[('H2', ch)], 'pos')):+.4f}")
QN = ('t', 'WE', 'Wp', 'W', 'NE', 'Np', 'Nc')
def binmean(st, nm):
    if (st, nm) not in BINS: return None
    _, rows, ph = BINS[(st, nm)]; ks = sorted(k for k in rows if k in ph); i0 = int(0.8 * len(ks))
    return np.mean([ph[k][:56].reshape(8, 7) for k in ks[i0:]], 0)
pr("=== H937p (GLOWNA P): granica k -> 0 srednich przedzialow (ostatnie 20 % cykli), dX_b = X_b(H2) - X_b(H); udzial przedzialow 0 i 7 w sum |dWp_b| >= 0,5 ===")
okp = {}
for ch in PCH:
    mb = {st: [binmean(st, nmof(ch, kt)) for kt, _ in KT] for st in ('H', 'H2')}
    if any(x is None for st in mb for x in mb[st]): pr(f"  {ch}: brak"); okp[ch] = False; continue
    lim = {st: np.polyfit([v for _, v in KT], np.stack([x.reshape(-1) for x in mb[st]]), 1)[1].reshape(8, 7) for st in mb}; d = lim['H2'] - lim['H']
    for j, q in enumerate(QN):
        pr(f"  {ch} {q:2s}: H " + ' '.join(f"{x:+.3e}" for x in lim['H'][:, j]) + " | dX " + ' '.join(f"{x:+.3e}" for x in d[:, j]) + f" | suma dX {d[:, j].sum():+.3e}")
    a = np.abs(d[:, 2]); fr = (a[0] + a[7]) / a.sum() if a.sum() > 0 else float('nan'); okp[ch] = fr >= 0.5
    pr(f"  {ch}: udzial przedzialow 0 i 7 w sum |dWp_b| {fr:.3f} -> {'T' if okp[ch] else 'N'}; udzial przedzialow 3 i 4 (apocentrum) {(a[3] + a[4]) / a.sum():.3f}")
pr(f"H937p (GLOWNA P): " + ', '.join(f"{c} {'T' if okp[c] else 'N'}" for c in PCH) + f" -> {'TAK' if all(okp[c] for c in PCH) else 'NIE'}")
pr("=== RAPORT: k 1 bez granicy -- dX_b = X_b(H2) - X_b(H) dla Ps i wodoru (Z / F=0 / F=1) ===")
for ch in list(PCH) + list(HCH):
    mH, m2 = binmean('H', nmof(ch, 'k10')), binmean('H2', nmof(ch, 'k10'))
    if mH is None or m2 is None: pr(f"  {ch}: brak"); continue
    for j, q in enumerate(QN): pr(f"  {ch:3s} {q:2s}: dX " + ' '.join(f"{x:+.3e}" for x in (m2 - mH)[:, j]) + f" | suma {(m2 - mH)[:, j].sum():+.3e} | H suma {mH[:, j].sum():+.3e}")
pr("=== RAPORT linie: bez nowych liczb (wodor Z -2,36e-9 od Parthey 2011, F=0 / F=1 -2,55e-8 / -2,57e-8 (929); o-Ps +3,31e-7 od Fee 1993 przy H4 (930)) ===")
