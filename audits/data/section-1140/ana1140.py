# 1140: hipoteza fazy spinu dla Ps (liczby z 1064 out, wiersz Ps n 2 L 3/2); rachunek bez biegow
from fractions import Fraction as Fr
from math import pi
HA_MHZ = 6.579683920502e9; MHZ_UEV = 4.135667696e-3
delta, s = 7.435424e-05, 5.585065e-05          # 1064 out, Ps n 2 L 3/2
# P1: czesc calkowita sum m_si * 2pi / 2pi
ints = sorted({float(a + b) for a in (Fr(1, 2), Fr(-1, 2)) for b in (Fr(1, 2), Fr(-1, 2))})
p1 = all(abs(x - round(x)) < 1e-12 for x in ints)
print("P1 sum m_s (obroty 2pi):", ints, "-> calkowite:", p1, "-> " + ("TAK" if p1 else "NIE"))
mu, n = 0.5, 2
c = mu / n**3 * (delta - s) / (2 * pi) * HA_MHZ
print(f"reszta (delta - s)/2pi = {(delta - s)/(2*pi):.6e}  (1 - rho) = {1 - s/delta:.6f}")
print(f"c = {c:.2f} MHz = {c*MHZ_UEV:.4f} ueV na jednostke sum m_s")
meas = 18501.02 - 8627.94
print(f"pomiar 2^3P2 - 2^3P0 = nu0 - nu2 = {meas:.2f} MHz = {meas*MHZ_UEV:.4f} ueV (Gurung 2020, Sheldon 2023)")
ok = False
for name, f in (("(a) M_S +1 / -1", 2.0), ("(b) wektorowy 1/2 / -1", 1.5)):
    R = f * c / meas; ok |= 0.5 <= R <= 2
    print(f"{name}: rozpietosc {f*c:.2f} MHz = {f*c*MHZ_UEV:.4f} ueV, R = {R:.4f}")
print("P2:", "TAK" if ok else "NIE")
print(f"P3: c / spin-orbita 3P2 prototypu bez 9/8 (3646 MHz) = {c/3646:.4f}; z 9/8 (4102) = {c/4102:.4f}")
