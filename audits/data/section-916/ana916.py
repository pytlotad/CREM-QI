# Audit 916: rules H916b, o, s, l, f + report (pre-registered in prereg916.txt).  Measures / limits from ../section-911/ana911.py (as ana912.py);
# engine values ../section-912/out/p912_*.txt.  Old readout (EJ) and event readout (Eev) from the same new files; 912 values recomputed from 910 / 911 archives.
import os, math, tarfile, numpy as np
D916 = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(D916, '..', 'section-911', 'ana911.py')
exec(open(__file__).read().split('# --- 911 runs')[0]); D = D916; __file__ = os.path.join(D, 'ana916.py')
O = os.path.join(D, 'out', 'runs'); _load = load; USE = {'col': 'EJ'}
def load(lines):
    h, c, st = _load(lines)
    if USE['col'] != 'EJ' and 'Eev' in c: c = dict(c); c['EJ'] = c['Eev']
    return h, c, st
M2E = lambda x: x / HA_MHZ * HA_EV * 1e6   # MHz -> ueV
def eng(sp, mode): return {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', f"p912_{'proton' if sp == 'H' else 'positron'}_{mode}.txt"))}
EA, EB = {sp: eng(sp, 'A') for sp in 'HP'}, {sp: eng(sp, 'B') for sp in 'HP'}; s2 = (137.0 / EA['H']['alpha_inv']) ** 2
TF = {910: tarfile.open(os.path.join(D, '..', 'section-910', 'runs', 'runs910.tar.xz')), 911: tarfile.open(os.path.join(D, '..', 'section-911', 'runs', 'runs911.tar.xz'))}
KT = {910: (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)), 911: (('k20', 2.0), ('k40', 4.0), ('k80', 8.0))}
ST = ((1, 1, 910), (2, 1, 911), (2, 3, 910)); NAMES = []
for sp in ('H', 'P'):
    for ch in CH[sp]:
        for n, l2, au in ST:
            for q in QS:
                for kt, v in KT[au]: NAMES.append((f"{ARM[ch]}_{sp}_{ch}_n{n}_L{l2}_q{q}_{kt}", au))
pr("=== H916b: wydruki bez Eev, Eev1 = archiwa 910 / 911 bajtowo ===")
nb = 0
for nm, au in NAMES:
    p = os.path.join(O, nm + '.txt')
    if not os.path.exists(p): pr(f"  {nm}: brak"); continue
    a = TF[au].extractfile(f"runs/{nm}.txt").read().decode().splitlines(); b = open(p).read().splitlines(); g = len(a) == len(b)
    if g:
        for x, y in zip(a, b):
            if x.startswith('# k t'): g &= y == x + ' Eev Eev1'
            elif x.startswith('#') or not x.strip(): g &= x == y
            else: g &= y.rsplit(' ', 2)[0] == x
    nb += g
    if not g: pr(f"  {nm}: ROZNE")
pr(f"H916b: {'TAK' if nb == len(NAMES) == 135 else 'NIE'} ({nb} / {len(NAMES)})")
def limits(src):
    RES = {}
    for sp in ('H', 'P'):
        for ch in CH[sp]:
            for n, l2, au in ST:
                def lines(q, kt):
                    nm = f"{ARM[ch]}_{sp}_{ch}_n{n}_L{l2}_q{q}_{kt}"
                    return TF[au].extractfile(f"runs/{nm}.txt").readlines() if src == 'arch' else open(os.path.join(O, nm + '.txt')).readlines()
                F = {q: serq([meas(kt, lines(q, kt), n, l2 / 2, v) for kt, v in KT[au]]) for q in QS}
                if any(F[q] is None for q in QS): RES[(sp, ch, n, l2)] = None; continue
                r0 = F[10]['rs'][0]; RES[(sp, ch, n, l2)] = dict(F=F, R00=lim(F, 'R0'), Rn=Rref(r0['mu'], r0['M'], r0['C'], float(n), l2 / 2), held=all(F[q]['held'] for q in QS), au=au)
    return RES
USE['col'] = 'EJ'; RA = limits('arch'); RO = limits('new'); USE['col'] = 'Eev'; RV = limits('new')
key = lambda n, l2: f"n{n}_L{l2}"; U = {'Z': None, 'F0': 'U0', 'F1': 'U1', 'pPs': 'U0', 'oPs': 'U1'}
def comp(sp, ch, n, l2, R):
    r = R[(sp, ch, n, l2)]; k = key(n, l2); Fe, Fc = EA[sp]['F_' + k], EB[sp]['F_' + k]; u = EA[sp][U[ch] + '_' + k] if U[ch] else 0.0
    return dict(d=s2 * r['R00'] * HA_MHZ, Fc=Fc, I=Fe + u - Fc, Fe=Fe, u=u, held=r['held'])
pr("=== H916o: stary odczyt z nowych plikow = 912 (z archiwow), |roznica s^2 D00| <= 1e-6 MHz ===")
oko = True
for sp in ('H', 'P'):
    for ch in CH[sp]:
        for n, l2, _ in ST:
            if RO[(sp, ch, n, l2)] is None or RA[(sp, ch, n, l2)] is None: oko = False; pr(f"  {sp} {ch} ({n}, {l2}/2): brak"); continue
            x = comp(sp, ch, n, l2, RO)['d'] - comp(sp, ch, n, l2, RA)['d']; oko &= abs(x) <= 1e-6 if sp == 'H' else True
            pr(f"  {sp} {ch:3s} ({n}, {l2}/2): s^2 D00 nowe {comp(sp, ch, n, l2, RO)['d']:+,.6f} 912 {comp(sp, ch, n, l2, RA)['d']:+,.6f} MHz, roznica {x:+.1e}")
pr(f"H916o: {'TAK' if oko else 'NIE'}")
pr("=== granice per (kanal, stan): R0 po k przy q (stary / ev), R00, s^2 D00_ev - F_cl ===")
for sp in ('H', 'P'):
    for ch in CH[sp]:
        for n, l2, au in ST:
            o, v = RO[(sp, ch, n, l2)], RV[(sp, ch, n, l2)]
            if o is None or v is None: pr(f"  {sp} {ch} ({n}, {l2}/2): brak / STOP"); continue
            co, cv = comp(sp, ch, n, l2, RO), comp(sp, ch, n, l2, RV)
            pr(f"  {sp} {ch:3s} ({n}, {l2}/2) [{au}]: R0(q 10/30/100) stary " + ' / '.join(f"{o['F'][q]['R0']:+.6e}" for q in QS) + " ev " + ' / '.join(f"{v['F'][q]['R0']:+.6e}" for q in QS)
               + f" | R00 {o['R00']:+.8e} R00_ev {v['R00']:+.8e} (ev - stary {M2E((v['R00'] - o['R00']) * s2 * HA_MHZ):+.3f} ueV) | s^2 D00 - F_cl stary {M2E(co['d'] - co['Fc']):+.3f}"
               f" ev {cv['d'] - cv['Fc']:+,.3f} MHz = {M2E(cv['d'] - cv['Fc']):+.3f} ueV (D00_ev / F_cl {cv['d'] / cv['Fc']:.6f}) trzymanie {'T' if v['held'] else 'N'}")
pr("=== H916s (GLOWNA S): |s^2 D00_ev - F_cl| <= 0,5 ueV ===")
oks = {}
for ch in CH['H']:
    g = []; s = []
    for n, l2, _ in ST:
        if RV[('H', ch, n, l2)] is None: g.append(False); s.append(f"({n}, {l2}/2) brak N"); continue
        c = comp('H', ch, n, l2, RV); x = M2E(c['d'] - c['Fc']); g.append(abs(x) <= 0.5); s.append(f"({n}, {l2}/2) {x:+.3f} ueV {'T' if g[-1] else 'N'}")
    oks[ch] = all(g); pr(f"  H {ch:3s}: " + '; '.join(s))
pr("H916s: " + ', '.join(f"{c} {'T' if v else 'N'}" for c, v in oks.items()) + f" -> {'TAK' if all(oks.values()) else 'NIE'}")
pr("=== LINIE 1S-2S (H916l): prototyp = Bohr + s^2 D00 + I; stary odczyt / ev; silnik ===")
CEN = 2466061413.187035; MEAS = {('H', 'Z'): CEN, ('H', 'F1'): CEN - 310.712, ('H', 'F0'): CEN + 932.137, ('P', 'oPs'): 1233607216.4, ('P', 'pPs'): None}
okl = {}; LN = {}
for sp in ('H', 'P'):
    B = EA[sp]['binding_MHz']
    for ch in CH[sp]:
        if any(R[(sp, ch, n, l2)] is None for R in (RO, RV) for n, l2 in ((1, 1), (2, 1))): pr(f"  {sp} {ch}: brak"); continue
        m = MEAS[(sp, ch)]; out = {}
        for lab, R in (('stary', RO), ('ev', RV)):
            a, b = comp(sp, ch, 1, 1, R), comp(sp, ch, 2, 1, R); out[lab] = 0.75 * B + (b['d'] + b['I']) - (a['d'] + a['I'])
        fe = 0.75 * B + (b['Fe'] + b['u']) - (a['Fe'] + a['u']); fp = out['ev']; LN[(sp, ch)] = (fp, fe, out['stary'])
        s = f"  {sp} {ch:3s} prototyp (ev): {fp:,.3f} MHz = {2.99792458e11 / fp:.6f} nm = {fp / HA_MHZ * HA_EV:.8f} eV"
        if m: s += f"; wobec pomiaru {fp - m:+,.3f} MHz = {(fp - m) / m:+.3e} = {M2E(fp - m):+.3f} ueV"
        if sp == 'H': okl[ch] = abs(fp - m) <= 1e-8 * m; s += f" {'T' if okl[ch] else 'N'}"
        s += f" [trzymanie 1S / 2S: {'T' if RV[(sp, ch, 1, 1)]['held'] else 'N'} / {'T' if RV[(sp, ch, 2, 1)]['held'] else 'N'}]"
        pr(s); pr(f"      stary odczyt {out['stary']:,.3f} MHz" + (f" ({out['stary'] - m:+,.3f})" if m else '') + f" | silnik {fe:,.3f} MHz" + (f" ({fe - m:+,.3f})" if m else '')
                 + f" | prototyp - silnik {fp - fe:+,.3f} MHz = {(fp - fe) / fe:+.3e} = {M2E(fp - fe):+.3f} ueV")
pr("H916l: " + ', '.join(f"{c} {'T' if okl.get(c) else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(okl.get(c) for c in CH['H']) else 'NIE'}")
if ('H', 'F1') in LN and ('H', 'F0') in LN:
    dp = LN[('H', 'F1')][0] - LN[('H', 'F0')][0]; de = LN[('H', 'F1')][1] - LN[('H', 'F0')][1]; do = LN[('H', 'F1')][2] - LN[('H', 'F0')][2]; okf = abs(dp + 1242.85) <= 1.0
    pr(f"=== H916f: F=1 - F=0 prototypu {dp:+,.3f} MHz = {M2E(dp):+.4f} ueV (pomiar -1 242,85; silnik {de:+,.3f}; stary odczyt {do:+,.3f}) {'T' if okf else 'N'}")
    pr(f"H916f: {'TAK' if okf else 'NIE'}")
if ('P', 'oPs') in LN and ('P', 'pPs') in LN:
    pr(f"  Ps o-Ps - p-Ps: prototyp {LN[('P', 'oPs')][0] - LN[('P', 'pPs')][0]:+,.3f} MHz, silnik {LN[('P', 'oPs')][1] - LN[('P', 'pPs')][1]:+,.3f} MHz")
