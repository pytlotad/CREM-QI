# Audit 988: rules H988i, a (pre-registered in prereg988.txt).  Written after the prereg.  Atomic units (hbar = 1, e = 1, m_e = 1), Coulomb strength k = 1.
import math
C = 137.035999177; HA_HZ = 6.579683920502e15; K = 1.0
PAIRS = [('wodor', 1.0, 1836.15267343), ('antywodor', 1.0, 1836.15267343), ('muonium', 1.0, 206.7682827), ('pozytonium', 1.0, 1.0)]   # CODATA 2022 mass ratios
print("=== H988i (GLOWNA I): kontakt importu 17 (postac kodu silnika) wobec przesuniecia dzialania dJ = k^2 / (2 c^2) ===")
worst = 0.0
for nm, m1, m2 in PAIRS:
    mu = m1 * m2 / (m1 + m2); Fm = 0.5 / m1 ** 2 + 0.5 / m2 ** 2 + 1.0 / (m1 * m2)
    for n in (1, 2, 3, 4):
        psi0 = (mu * K) ** 3 / (math.pi * n ** 3)                      # |psi(0)|^2 of an S state
        c17 = math.pi * K * psi0 * Fm / C ** 2                           # engine import-17 contact (crem_collapse.hpp)
        dJ = K ** 2 / (2 * C ** 2); cph = (mu * K ** 2 / n ** 3) * dJ    # (dE_B / dJ) dJ, E_B = -mu k^2 / (2 J^2), J = n
        rel = abs(cph / c17 - 1); worst = max(worst, rel)
        print(f"  {nm:10s} n {n}: import 17 {c17 * HA_HZ / 1e9:.6f} GHz | z dzialania {cph * HA_HZ / 1e9:.6f} GHz | wzglednie {rel:.2e}")
print(f"H988i (GLOWNA I): max {worst:.2e} -> {'TAK' if worst <= 1e-12 else 'NIE'}")
print("=== H988a: L5a zastepuje import wyprowadzeniem (kryterium 987 a) ===")
print("  prereg 946 (JUZ PRZED PREREGIEM): delta = -pi / C^2 obliczone z wyniku Darwina (Darwin = omega alfa^2 / 2 -> dJ = alfa^2 / 2) -- wielkosc skoku jest wejsciem;")
print("  dynamika 946 / 947 wyprowadza tylko przeniesienie stalego dJ na energie (1 / n^3, niezaleznosc od mas) -- to samo co postac importu.")
print("H988a: NIE")
