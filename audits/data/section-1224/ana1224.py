# Audit 1224: Ps n=2 lines of track 1116 (1222 nu_J, 1215 2^3S1-2^1P1) plus the m alpha^5 block (no runs).
# V1: engine import #24 (720) = +266.04 MHz in every 2S - 2P interval (formula640: engine - formula).  V2: full alpha^5 of the QM formula (640):
# spin-independent 2S +357.39, 2P -2.91, S spin part -125.6871 (track 1116 has no alpha^5 in S; P spin parts via g_e in the spin runs).
import os
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(s): OUT.append(s); print(s)
def chk(f, s): assert s in open(os.path.join(D, '..', f)).read(), (f, s)
chk('section-640/out/formula640.txt', 'engine-formula -266.04'); chk('section-640/out/formula640.txt', '2S 357.39 2P -2.91 MHz')
chk('section-640/out/formula640.txt', 'S formula -125.6871 engine -31.4218'); chk('section-1215/out/ana1215.txt', 'LO +10949.284')
for s in ('18270.994', '12784.940', '8399.291'): chk('section-1222/out/ana1222.txt', s)
chk('section-1215/out/ana1215.txt', '= +10958.030 MHz')
LO, cP = 10949.284, 10958.030
V1 = 266.04; V2 = 357.39 + 2.91 - 125.6871
LINES = [('nu0', 18270.994, 18501.02, 0.61, 'Gurung 2020'), ('nu1', 12784.940, 13012.42, 1.68, 'Hagena 1993'), ('nu2', 8399.291, 8627.94, 0.95, 'Sheldon 2023'),
         ('23S1-21P1', 10958.030, 11180.0, 6.40, 'Ley 1994')]
C = 299792458e3 / 1e6; EV = 4.135667696e-3
res = {}
for nm, add in (('V1 (#24 silnika)', V1), ('V2 (pelne alpha^5 640)', V2)):
    P(f'== {nm}: +{add:.4f} MHz w kazdym przedziale 2S - 2P ==')
    r = []
    for k, v, m, s, ref in LINES:
        x = v + add; d = x - m; r.append(d)
        P(f'  {k:10s} {x:.3f} MHz = {C / x:.4f} mm = {x * EV:.4f} ueV; pomiar {m} ({s}) {ref}: {d:+.3f} MHz = {d * EV * 1e3:+.2f} neV (z {d / s:+.2f}, wzgl. {d / m:+.2e})')
    res[nm] = r
r1, r2 = res['V1 (#24 silnika)'], res['V2 (pelne alpha^5 640)']
m1 = sum(r1) / 4; sp1 = max(r1) - min(r1)
a = sp1 <= 15 and 33 <= m1 <= 42
P(f'H1224a: V1 rozrzut 4 reszt {sp1:.3f} MHz (<= 15), srednia {m1:+.3f} MHz (w [33, 42]) -> {"TAK" if a else "NIE"}')
b = all(abs(x) <= 10 for x in r2[:3])
P(f'H1224b: V2 |reszta nu_J| {", ".join(f"{x:+.3f}" for x in r2[:3])} (<= 10) -> {"TAK" if b else "NIE"}; 23S1-21P1 {r2[3]:+.3f} (raport)')
P(f'raport: c_P - LO = {cP - LO:+.3f} MHz (nadwyzka toru 1116 nad LO, 1215); S spin alpha^5 brakujacy w silniku przed 720: -125.6871 - (-31.4218) = {-125.6871 + 31.4218:+.4f}; '
  f'V1 - V2 = {V1 - V2:+.4f} MHz = jedna petla kontaktu / anihilacji 2^3S1 obecna w silniku (575), nieobecna w torze 1116')
P('kanaly: o-Ps (nu_J), p-Ps / o-Ps (23S1-21P1); blok alpha^5 niezalezny od spinu jednakowy, czesc S spinowa tylko 2^3S1 (o-Ps)')
open(os.path.join(D, 'out', 'ana1224.txt'), 'w').write('\n'.join(OUT) + '\n')
