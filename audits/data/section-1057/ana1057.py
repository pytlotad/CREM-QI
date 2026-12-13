# Audit 1057: Sommerfeld-Dirac review -- spin as a finite shift of the angular action, k = L + sigma.  Verdicts H1057i, m, q, c, s, p, r
# -> out/ana1057.txt.  Written after prereg1057.txt.  No runs; mpmath 50 digits; Fractions for the first-order algebra.
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps = 50
pr = lambda *a: print(*a, flush=True)
A = 1 / mp.mpf('137.035999177'); C = 1 / A                     # CODATA 2022 (engine)
MP = mp.mpf('1836.15267343'); MU = MP / (1 + MP)               # hydrogen reduced mass (prototype jobs 880-1056)
HZ = mp.mpf('6.579683920502e9'); HC = mp.mpf('1239.84198433'); EVH = mp.mpf('27.211386245988')   # MHz/Ha, eV nm, eV/Ha
MEAS, SMEAS = 10969.045, 0.015                                  # 2P3/2 - 2P1/2, Hagley & Pipkin 1994 (Model.md)
def ES(nr, k, mu=MU):
    return mu * C**2 * ((1 + A**2 / (nr + mp.sqrt(k**2 - A**2))**2) ** mp.mpf(-0.5) - 1)
def ED(n, j, mu=MU):
    kk = j + mp.mpf(0.5); return mu * C**2 * ((1 + A**2 / (n - kk + mp.sqrt(kk**2 - A**2))**2) ** mp.mpf(-0.5) - 1)
H = {}
pr("=== H1057i: Sommerfeld(n - j - 1/2, j + 1/2) = Dirac(n, j) ===")
mx = mp.mpf(0)
for n in range(1, 5):
    for twoj in range(1, 2 * n, 2):
        j = mp.mpf(twoj) / 2; d = abs(ES(n - j - mp.mpf(0.5), j + mp.mpf(0.5)) - ED(n, j)); mx = max(mx, d)
pr(f"  max |E_S - E_D| = {mp.nstr(mx, 3)} Ha (n <= 4, wszystkie j)"); H['i'] = mx < mp.mpf('1e-40')
pr("=== H1057m: (J_r - sigma, L + sigma) = (n - j - 1/2, j + 1/2) ===")
okm = True; zero = []
for n in range(1, 5):
    for l in range(n):
        for sg in (Fr(1, 2), Fr(-1, 2)):
            Jr, L = Fr(n - l - 1) + Fr(1, 2), Fr(l) + Fr(1, 2); k = L + sg; j = l + sg
            if k == 0: zero.append((n, l, sg)); continue
            okm &= (Jr - sg, k) == (n - j - Fr(1, 2), j + Fr(1, 2)) and j >= Fr(1, 2)
pr(f"  wszystkie pary zgodne: {okm}; k = 0 tylko dla {[(n, l, str(s)) for n, l, s in zero]}")
H['m'] = okm and all(l == 0 and s < 0 for n, l, s in zero) and len(zero) == 4
pr("=== H1057q / H1057c: pierwszy rzad alpha^2 (w jednostkach mu alpha^2 / (2 n^3)) ===")
okq = okc = True
for l in range(1, 7):
    L = Fr(l) + Fr(1, 2); up = 1 / L - 1 / (L + Fr(1, 2)); dn = 1 / L - 1 / (L - Fr(1, 2))
    split = up - dn; der = 2 * Fr(1, 2) / L**2; f = split / der; f957 = (Fr(l) + Fr(1, 2))**2 / (l * (l + 1))
    w = (2 * l + 2) * up + (2 * l) * dn          # 2j + 1 weights: j = l + 1/2 -> 2l + 2, j = l - 1/2 -> 2l
    okq &= f == f957; okc &= w == 0
    pr(f"  l {l}: przesuniecia j = l+1/2 {str(up):>8s}, j = l-1/2 {str(dn):>8s}; regula / pochodna = {f} (957: {f957}); suma z wagami 2j+1 = {w};"
       f" polozenie wzgl. srodka {str(up / split):>6s} / {str(dn / split):>6s} Delta")
H['q'], H['c'] = okq, okc
pr("=== H1057s: stany S (L = 1/2 -> k = 1) ===")
L = Fr(1, 2); sh = 1 / L - 1 / (L + Fr(1, 2)); pr(f"  pierwszy rzad: {sh} x mu alpha^2 / (2 n^3) (cel 946: 1)"); H['s'] = sh == 1
for n, ref946, refc in ((1, 175.085, 175.093), (2, 21.902, 21.887)):
    full = ES(n - 1, 1) - ES(n - 1 + mp.mpf(0.5), mp.mpf(0.5)); first = MU * A**2 / (2 * n**3)
    pr(f"  {n}S: pelny wzor {mp.nstr(full * HZ / 1000, 9)} GHz = {mp.nstr(full * EVH * 1e6, 7)} ueV; pierwszy rzad {mp.nstr(first * HZ / 1000, 9)} GHz;"
       f" 946 (dynamika) {ref946} GHz, cel 946 {refc} GHz")
pr("=== H1057p: 2P3/2 - 2P1/2 z reguly (Dirac, masa zredukowana, bez QED) ===")
d = (ED(2, mp.mpf(1.5)) - ED(2, mp.mpf(0.5))) * HZ; dev = (d - MEAS) / MEAS
pr(f"  {mp.nstr(d, 10)} MHz = {mp.nstr(HC / (d / HZ * EVH) * 1e-7, 6)} cm = {mp.nstr(d / HZ * EVH * 1e6, 7)} ueV; pomiar {MEAS}({SMEAS}) MHz;"
   f" wzgl. {mp.nstr(dev, 4)} = {mp.nstr((d - MEAS) / HZ * EVH * 1e6, 4)} ueV")
pr(f"  dla porownania: 957 (import 9/8) 10 959,062 MHz (-9,1e-4); 956 (pochodna) 9 732,31 MHz (-1,13e-1)")
H['p'] = abs(dev) < 2e-3
e2s = ED(2, mp.mpf(0.5)); e2p1 = ED(2, mp.mpf(0.5)); e2p3 = ED(2, mp.mpf(1.5))
cen = (2 * e2p1 + 4 * e2p3) / 6; old = ES(mp.mpf(0.5), mp.mpf(1.5))
pr(f"  srodek 2P (wagi 2j+1) - poziom L = 3/2 (Sommerfeld k = 3/2, dzisiejszy srodek modelu): {mp.nstr((cen - old) * HZ, 8)} MHz;"
   f" 2S1/2 - 2P1/2 = {mp.nstr((e2s - e2p1) * HZ, 3)} MHz (bez Lamba)")
pr("=== RAPORT: pozytonium (regula jednocialowa, mu = 1/2 -- nie fizyka Ps) ===")
dps = (ED(2, mp.mpf(1.5), mp.mpf(0.5)) - ED(2, mp.mpf(0.5), mp.mpf(0.5))) * HZ
pr(f"  2P3/2 - 2P1/2 przy mu = 1/2: {mp.nstr(dps, 8)} MHz -- bez znaczenia dla Ps (spin-spin, anihilacja, oba spiny); p-Ps / o-Ps nie dotyczy")
pr("=== WERDYKTY ===")
H['r'] = H['q'] and H['c'] and H['s']
for k in 'imqcspr': pr(f"H1057{k}: {'TAK' if H[k] else 'NIE'}")
