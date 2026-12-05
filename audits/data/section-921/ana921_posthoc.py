# Audit 921 POST HOC (after the results, not rules): (a) spin phase in J_tot vs the spin-orbit energy over the cycle, (b) scaling of the chi radial
# impulse and of x_chi with q, (c) torque ranking.  Reads out/runs (P runs, FEM 1).
import os, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); TW = 2 * np.pi
def parse(nm):
    h = {}; cols = None; R = []
    for l in open(os.path.join(O, nm + '.txt')):
        if l.startswith('# 871'): t = l.split()[2:]; h = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif l.startswith('# k t'): cols = l.split()[1:]
        elif l.strip() and not l.startswith('#'): R.append([float(x) for x in l.split()])
    q = np.array(R); return h, {c: q[:, i] for i, c in enumerate(cols)}
print("(a) faza spinu na cykl (MS1 Phi1 + MS2 Phi2) / 2 pi wobec <h_so> T_cyklu / 2 pi (ostatnie 20 % cykli)")
RS = {}
for nm in sorted(p[:-4] for p in os.listdir(O) if p.startswith('P_') and p.endswith('.txt')):
    h, c = parse(nm); i0 = int(0.8 * len(c['t'])); T = np.diff(c['t'])[i0 - 1:]
    sp = ((h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / TW)[i0:]; so = (c['hso'][i0:] * T) / TW
    t = nm.split('_'); RS[(t[2], t[3], int(t[4][1:]), int(t[6][1:]))] = c, i0
    if h['MS1'] != 0 or h['MS2'] != 0: print(f"  {nm:28s} spin {sp.mean():+.6e}  h_so T / 2 pi {so.mean():+.6e}  roznica {sp.mean() - so.mean():+.2e} ({(sp.mean() - so.mean()) / so.mean():+.1e})")
print("(b) skalowanie z q (1S): I_c / q, x_chi, x_chi q, N_c / q")
for sp, chs in (('H', ('Z', 'F0', 'F1')), ('P', ('pPs', 'oPs'))):
    for ch in chs:
        row = []
        for q in (10, 30, 100):
            c, i0 = RS[(sp, ch, 1, q)]; dr = c['dpr'][i0:]; x = (dr - np.round(dr.mean())).mean()
            row.append(f"q{q}: I_c/q {c['Ic'][i0:].mean() / q:+.4e} x_chi {x:+.3e} x_chi q {x * q:+.3e} N_c/q {c['Nc'][i0:].mean() / q:+.3e}")
        print(f"  {sp} {ch:3s} " + ' | '.join(row))
print("(c) moment na cykl, 1S q 10: |N| skladnikow od najwiekszego")
for sp, chs in (('H', ('Z', 'F0')), ('P', ('pPs', 'oPs'))):
    for ch in chs:
        c, i0 = RS[(sp, ch, 1, 10)]; v = sorted(((abs(c['N' + x][i0:].mean()), x) for x in 'EBXLSpco'), reverse=True)
        print(f"  {sp} {ch:3s} " + ' '.join(f"{x} {a:.2e}" for a, x in v))
