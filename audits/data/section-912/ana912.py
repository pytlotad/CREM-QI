# Audit 912: prototype energy target as in the engine (pre-registered in prereg912.txt).  No runs: D00 from ../section-910 and ../section-911 archives
# with the measures and limits of ana910.py / ana911.py; engine values from out/p912_{proton,positron}_{A,B}.txt (p912.cpp).
import os, math, tarfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); pr = lambda *a: print(*a, flush=True)
src = open(os.path.join(D, '..', 'section-911', 'ana911.py')).read(); __file__ = os.path.join(D, '..', 'section-911', 'ana911.py')
D912 = D; exec(src.split("# --- 911 runs")[0]); D = D912; __file__ = os.path.join(D, "ana912.py")   # load, Rref, dphiS, meas, held, serq, lim, HA_MHZ, HA_EV, QS, CH, ARM
C_M = 137.0
def eng(sp, mode): return {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, 'out', f"p912_{'proton' if sp == 'H' else 'positron'}_{mode}.txt"))}
EA, EB = {sp: eng(sp, 'A') for sp in 'HP'}, {sp: eng(sp, 'B') for sp in 'HP'}
s2 = (C_M / EA['H']['alpha_inv']) ** 2; pr(f"alpha^-1 silnika {EA['H']['alpha_inv']:.9f}; s^2 = (137 / alpha^-1)^2 = {s2:.9f}")
TF = {910: tarfile.open(os.path.join(D, '..', 'section-910', 'runs', 'runs910.tar.xz')), 911: tarfile.open(os.path.join(D, '..', 'section-911', 'runs', 'runs911.tar.xz'))}
KT = {910: (('k05', 0.5), ('k10', 1.0), ('k20', 2.0)), 911: (('k20', 2.0), ('k40', 4.0), ('k80', 8.0))}
ST = ((1, 1, 910), (2, 1, 911), (2, 3, 910)); RES = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        for n, l2, au in ST:
            F = {q: serq([meas(kt, TF[au].extractfile(f"runs/{ARM[ch]}_{sp}_{ch}_n{n}_L{l2}_q{q}_{kt}.txt").readlines(), n, l2 / 2, v) for kt, v in KT[au]]) for q in QS}
            r0 = F[10]['rs'][0]; RES[(sp, ch, n, l2)] = dict(R00=lim(F, 'R0'), Rn=Rref(r0['mu'], r0['M'], r0['C'], float(n), l2 / 2), held=all(F[q]['held'] for q in QS), au=au)
key = lambda n, l2: f"n{n}_L{l2}"; U = {'Z': None, 'F0': 'U0', 'F1': 'U1', 'pPs': 'U0', 'oPs': 'U1'}
M2E = lambda x: x / HA_MHZ * HA_EV * 1e6   # MHz -> ueV
pr("=== skladniki per stan i kanal [MHz] (F_eng, U: silnik domyslny; F_cl: czesc klasyczna przy L Langera; I = F_eng + U - F_cl) ===")
LV = {}
for sp in ('H', 'P'):
    for ch in CH[sp]:
        for n, l2, au in ST:
            r = RES[(sp, ch, n, l2)]; k = key(n, l2); Fe, Fc = EA[sp]['F_' + k], EB[sp]['F_' + k]; u = EA[sp][U[ch] + '_' + k] if U[ch] else 0.0
            d = s2 * r['R00'] * HA_MHZ; rn = s2 * r['Rn'] * HA_MHZ; I = Fe + u - Fc; LV[(sp, ch, n, l2)] = dict(d=d, Fc=Fc, I=I, Fe=Fe, u=u, rn=rn, held=r['held'])
            pr(f"  {sp} {ch:3s} ({n}, {l2}/2) [{au}]: F_eng {Fe:+,.3f} U {u:+,.3f} F_cl {Fc:+,.3f} I {I:+,.3f} | s^2 R_ref(J=n) {rn:+,.3f} ({rn / Fc - 1:+.2e}) |"
               f" s^2 D00 {d:+,.3f} (D00/F_cl {d / Fc:.5f}, D00 - F_cl {d - Fc:+,.3f} MHz = {M2E(d - Fc):+.3f} ueV) trzymanie {'T' if r['held'] else 'N'}")
pr("=== H912e: |s^2 R_ref(J = n) - F_cl| <= 1e-3 |F_cl| (wodor; Ps raport) ===")
oke = {}
for sp in ('H', 'P'):
    v = [abs(LV[(sp, 'Z' if sp == 'H' else 'pPs', n, l2)]['rn'] / LV[(sp, 'Z' if sp == 'H' else 'pPs', n, l2)]['Fc'] - 1) for n, l2, _ in ST]; oke[sp] = max(v) <= 1e-3
    pr(f"  {sp}: " + ', '.join(f"({n}, {l2}/2) {x:.2e}" for (n, l2, _), x in zip(ST, v)) + f" -> {'T' if oke[sp] else 'N'}")
pr(f"H912e: {'TAK' if oke['H'] else 'NIE'}")
pr("=== H912s (GLOWNA S): |s^2 D00 - F_cl| <= 0,01 |F_cl| ===")
for sp in ('H', 'P'):
    for ch in CH[sp]:
        pr(f"  {sp} {ch:3s}: " + ', '.join(f"({n}, {l2}/2) {LV[(sp, ch, n, l2)]['d'] / LV[(sp, ch, n, l2)]['Fc']:.5f} {'T' if abs(LV[(sp, ch, n, l2)]['d'] / LV[(sp, ch, n, l2)]['Fc'] - 1) <= 0.01 else 'N'}" for n, l2, _ in ST))
oks = {ch: all(abs(LV[('H', ch, n, l2)]['d'] / LV[('H', ch, n, l2)]['Fc'] - 1) <= 0.01 for n, l2, _ in ST) for ch in CH['H']}
pr("H912s: " + ', '.join(f"{ch} {'T' if v else 'N'}" for ch, v in oks.items()) + f" -> {'TAK' if all(oks.values()) else 'NIE'}")
pr("=== LINIE 1S-2S: prototyp (Bohr + s^2 D00 + I) i silnik (Bohr + F_eng + U) ===")
CEN = 2466061413.187035; MEAS = {('H', 'Z'): CEN, ('H', 'F1'): CEN - 310.712, ('H', 'F0'): CEN + 932.137, ('P', 'oPs'): 1233607216.4, ('P', 'pPs'): None}
okc = {}; okl = {}; okm = {}; LN = {}
for sp in ('H', 'P'):
    B = EA[sp]['binding_MHz']
    for ch in CH[sp]:
        a, b = LV[(sp, ch, 1, 1)], LV[(sp, ch, 2, 1)]
        fp = 0.75 * B + (b['d'] + b['I']) - (a['d'] + a['I']); fe = 0.75 * B + (b['Fe'] + b['u']) - (a['Fe'] + a['u']); LN[(sp, ch)] = (fp, fe); m = MEAS[(sp, ch)]
        dm = fp - fe
        if sp == 'H': okc[ch] = abs(fe - m) <= 10.0; okl[ch] = abs(fp - m) <= 1e-6 * m; okm[ch] = abs(dm) <= 1000.0
        pr(f"  {sp} {ch:3s} prototyp: {fp:,.3f} MHz = {2.99792458e11 / fp:.6f} nm = {fp / HA_MHZ * HA_EV:.8f} eV"
           + (f"; wobec pomiaru {fp - m:+,.3f} MHz = {(fp - m) / m:+.3e} = {M2E(fp - m):+.3f} ueV" + (f" {'T' if okl[ch] else 'N'}" if sp == 'H' else '') if m else '; pomiaru brak')
           + f" [trzymanie 1S / 2S: {'T' if a['held'] else 'N'} / {'T' if b['held'] else 'N'}]")
        pr(f"      silnik:   {fe:,.3f} MHz" + (f"; wobec pomiaru {fe - m:+,.3f} MHz = {(fe - m) / m:+.3e}" + (f" {'T' if okc[ch] else 'N'}" if sp == 'H' else '') if m else '')
           + f" | prototyp - silnik {dm:+,.3f} MHz = {dm / fe:+.3e} = {M2E(dm):+.3f} ueV" + (f" {'T' if okm[ch] else 'N'}" if sp == 'H' else ''))
for lab, (x, y) in (('wodor F=1 - F=0', (('H', 'F1'), ('H', 'F0'))), ('Ps o-Ps - p-Ps', (('P', 'oPs'), ('P', 'pPs')))):
    dp, de = LN[x][0] - LN[y][0], LN[x][1] - LN[y][1]
    pr(f"  {lab}: prototyp {dp:+,.3f} MHz = {M2E(dp):+.4f} ueV, silnik {de:+,.3f} MHz" + (' (pomiar -1 242,85 MHz)' if x[0] == 'H' else ''))
d = LN[('H', 'F1')][1] - LN[('H', 'F0')][1]; okf = abs(d + 1242.85) <= 1.0
pr(f"H912c (sonda): linia silnika w 10 MHz: " + ', '.join(f"{ch} {'T' if v else 'N'}" for ch, v in okc.items()) + f"; F=1 - F=0 {d:+.3f} {'T' if okf else 'N'} -> {'TAK' if all(okc.values()) and okf else 'NIE'}")
pr("H912l (GLOWNA L): " + ', '.join(f"{ch} {'T' if v else 'N'}" for ch, v in okl.items()) + f" -> {'TAK' if all(okl.values()) else 'NIE'}")
pr("H912m: " + ', '.join(f"{ch} {'T' if v else 'N'}" for ch, v in okm.items()) + f" -> {'TAK' if all(okm.values()) else 'NIE'}")
