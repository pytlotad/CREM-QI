# 1135: warunek spojnosci zegara chi (1125) wobec reguly k = L + sigma; ulamki + mpmath, bez biegow
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps = 50
a = 1/mp.mpf(137)               # C = 137 jak w prototypie
def E(n, k):                    # wspolna postac Sommerfelda (k = L) i Diraca (k = |kappa|)
    return (1 + (a/(n - k + mp.sqrt(k*k - a*a)))**2)**mp.mpf(-0.5)
h = Fr(1, 2); p1 = p2 = True; rows = 0; worst = mp.mpf(0)
for n in range(1, 7):
    for l in range(n):
        for ms in (h, -h):
            L = l + h + ms
            if L == 0:
                print(f"n {n} l {l} m_s {ms}: L = 0 wykluczone (j = -1/2)"); continue
            j = l + ms; kap = j + h
            dpr = n - L - h + ms
            ok1 = (dpr.denominator == 1) and (L == kap) and (L >= 1)
            d = abs(E(n, mp.mpf(L.numerator)/L.denominator) - E(n, mp.mpf(kap.numerator)/kap.denominator))
            # Dirac niezaleznie: E = [1 + (a/(n - |kappa| + sqrt(kappa^2 - a^2)))^2]^-1/2 z |kappa| = j + 1/2
            p1 &= ok1; rows += 1; worst = max(worst, d)
            print(f"n {n} l {l} m_s {str(ms):>4} L {str(L):>3} j {str(j):>4} |kappa| {str(kap):>3} dpr {str(dpr):>3}  P1 {'TAK' if ok1 else 'NIE'}")
p2 = worst < mp.mpf(10)**-40
print(f"wiersze {rows}; P1 {'TAK' if p1 else 'NIE'}; P2 max |E_S - E_D| = {mp.nstr(worst, 5)} -> {'TAK' if p2 else 'NIE'}")
# skala: 2P3/2 - 2P1/2 z tej postaci (bez protonu, bez odrzutu), Ha -> MHz
Ha = mp.mpf('6.579683920502e9')
print("2P3/2 - 2P1/2 (C = 137, m = 1):", mp.nstr((E(2, 2) - E(2, 1))*137**2*Ha, 10), "MHz")
