# Audit 1229: per-run excess of the S-state shift runs of track 1116 (1215 n = 2, 1217 n = 1) over first-order LO.
# Model: S_run = S_LO (1 + a) + b S_LO^2, curvature of E = -mu / (2 J^2) at J = n: b_pred = -(3/2) n^2 / (HA mu) (HA with s^2 as the readings).
# Then contact and annihilation recomputed from curvature- and scale-corrected run shifts; HFS 1S with one loop - a_e (1228) for both variants.
import os, re, math
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(s): OUT.append(s); print(s)
t15, t17 = (open(os.path.join(D, '..', f'section-{s}', 'out', f'ana{s}.txt')).read() for s in ('1215', '1217'))
def run(t, nm): return float(re.search(rf'  {nm}: END.*?E - E\([A-Za-z0-9_]+\) ([-+0-9.]+) MHz', t).group(1))
R = {1: {k: run(t17, k) for k in ('B1_k4', 'O1_k4', 'O1_k8', 'P1_k4')}, 2: {k: run(t15, k) for k in ('B_k2', 'O_k2', 'O_k4', 'Pp_k2')}}
a_ = 7.2973525693e-3; X = a_ ** 4 * 1.2355899662e20 / 1e6; G = (2.00231930436 / 2) ** 2
HA = 6.579683920502e9 * (137 / 137.035999177) ** 2; mu = 0.5
P(f'X {X:.3f} MHz, (g_e/2)^2 {G:.9f}, HA mu {HA * mu:.6e} MHz')
res = {}
for n in (1, 2):
    f = 8 / n ** 3; Bl, Xc, Al = 3 / 96 * X * f, 4 / 96 * X * f * G, 3 / 96 * X * f
    tgt = {'B': Bl, 'O': Bl + Xc / 4 + Al, 'P': Bl - 3 * Xc / 4}; bp = -1.5 * n ** 2 / (HA * mu)
    P(f'== n {n}: LO z g_e: B {Bl:.3f}, O {tgt["O"]:.3f}, P {tgt["P"]:.3f} MHz; b_pred {bp:.4e} 1/MHz ==')
    av = {}
    for k, S in R[n].items():
        T = tgt[k[0]]; ex = S - T; cur = bp * T * T; av[k] = (ex - cur) / T
        P(f'  {k}: S {S:+.3f}, LO {T:+.3f}, nadwyzka {ex:+.3f} MHz ({ex / T:+.3e}); krzywizna {cur:+.3f}; a = (nadwyzka - krzywizna) / LO {av[k]:+.4e}')
    kb, ko = [k for k in R[n] if k[0] == 'B'][0], [k for k in R[n] if k[0] == 'O']
    # fit a, b from B and first O run
    S1, T1, S2, T2 = R[n][kb], tgt['B'], R[n][ko[0]], tgt['O']
    bf = ((S2 - T2) / T2 - (S1 - T1) / T1) / (T2 - T1); af = (S1 - T1) / T1 - bf * T1
    P(f'  dopasowanie z {kb} i {ko[0]}: a {af:+.4e}, b {bf:.4e} (b / b_pred {bf / bp:.4f})')
    res[n] = dict(bp=bp, bf=bf, a=[av[kb]] + [av[k] for k in ko], tgt=tgt, av=av, Xc=Xc, Al=Al)
hb = all(abs(res[n]['bf'] / res[n]['bp'] - 1) <= 0.1 for n in (1, 2))
P(f'H1229b (krzywizna = -(3/2) n^2 / (HA mu) w 10 % przy n 1 i 2): {"TAK" if hb else "NIE"}')
ha = all(max(res[n]['a']) - min(res[n]['a']) <= 2e-5 for n in (1, 2))
P('H1229a (a wspolne dla B i O przy danym n, rozrzut <= 2e-5): ' + '; '.join(f'n {n}: {min(res[n]["a"]):+.4e} .. {max(res[n]["a"]):+.4e}' for n in (1, 2)) + f' -> {"TAK" if ha else "NIE"}')
# contact and annihilation from corrected shifts: S_lin = (S - b_pred S_LO^2) / (1 + a_n), a_n = mean over B and O runs
hr = True
for n in (1, 2):
    r = res[n]; an = sum(r['a']) / len(r['a']); kb = [k for k in R[n] if k[0] == 'B'][0]; ko = [k for k in R[n] if k[0] == 'O'][0]; kp = [k for k in R[n] if k[0] == 'P'][0]
    lin = {k: (R[n][k] - r['bp'] * r['tgt'][k[0]] ** 2) for k in (kb, ko, kp)}
    for lab, sc in (('bez krzywizny', 1.0), ('bez krzywizny i / (1 + a)', 1 + an)):
        Cp = (lin[kp] - lin[kb]) / sc; Co = (lin[ko] - lin[kb]) / sc; Xc = -4 * Cp / 3; Aa = Co - Xc / 4
        P(f'  n {n} {lab}: kontakt / (LO (g_e/2)^2) {Xc / r["Xc"]:.6f}, anihilacja / LO {Aa / r["Al"]:.6f}; HFS {Co - Cp:.3f} MHz')
        if sc != 1.0: hr &= abs(Xc / r['Xc'] - 1) <= 3e-5 and abs(Aa / r['Al'] - 1) <= 3e-5
        if n == 1:
            L1 = -(a_ / math.pi) * (8 / 9 + math.log(2) / 2) * X; ae = 4 / 7 * 7 / 12 * X * (G - 1); v = Co - Cp + L1 - ae; d = v - 203389.1
            P(f'    HFS 1S + jedna petla - a_e: {v:.3f} MHz = {299792.458 / v:.4f} mm = {v * 4.135667696e-3:.4f} ueV; Ritter 1984 203389.1(0.74): {d:+.3f} MHz (z {d / 0.74:+.1f}); + alpha^6 ln (+19,125): {d + 19.125:+.3f}')
P(f'H1229r (po krzywiznie i skali: kontakt i anihilacja w 3e-5 od LO przy n 1 i 2): {"TAK" if hr else "NIE"}')
for n in (1, 2):
    N, L = n, 0.5; s = -44 / (64 * N ** 5) + 3 / (4 * N ** 4 * L); P(f'  raport: wzgledna pochodna relatywistyczna LO (Ferrell, l = 0) dE4/dN / (mu / N^3) przy n {n}: {s * X / (HA * mu / N ** 3) * (137 / 137.035999177) ** 0:.3e} (a {sum(res[n]["a"]) / len(res[n]["a"]):+.3e})')
P('kanaly: o-Ps (O: kontakt +1/4 + anihilacja), p-Ps (P: kontakt -3/4), B bez spinu; HFS = O - P')
open(os.path.join(D, 'out', 'ana1229.txt'), 'w').write('\n'.join(OUT) + '\n')
