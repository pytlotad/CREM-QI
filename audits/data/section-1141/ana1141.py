# 1141: wklad stalych silnika do reszty 1S - 2S wodoru (double jak w silniku)
import math
pi = 3.14159265358979323846
eps0, c, e, me = 8.8541878188e-12, 299792458.0, 1.602176634e-19, 9.1093837139e-31   # physical_constants.hpp (CODATA 2022, 724)
h = 6.62607015e-34; hbar = h / (2.0 * pi); k = 1.0 / (4.0 * pi * eps0)
alpha = k * e * e / (hbar * c)
Rc_eng = alpha**2 * me * c**2 / (2.0 * h) / 1e6          # MHz
Rc_cod, u_Rc = 3.2898419602500e9, 0.0000000000036e15 / 1e6   # MHz, NIST CODATA 2022 (Value?rydchz)
mp = 1.67262192595e-27                                   # m_p silnika (physical_constants.hpp / particle_species.hpp)
mu = mp / (me + mp)
res = 2466061413.1831998825 - 2466061413.187035          # 1046 / 1013, MHz
dR = 0.75 * mu * (Rc_eng - Rc_cod); uR = 0.75 * mu * u_Rc
print(f"1/alpha silnika = {1/alpha:.9f}")
print(f"R_inf c silnik = {Rc_eng:.6f} MHz; CODATA 2022 = {Rc_cod:.6f}({u_Rc:.4f}) MHz; roznica {Rc_eng - Rc_cod:+.6f} MHz = {(Rc_eng - Rc_cod)/Rc_cod:+.3e}")
print(f"reszta 1S-2S = {res:+.7f} MHz = {res*4.135667696e-3*1e3:+.6f} neV")
print(f"d_R = 0,75 (mu/m_e) dRc = {dR:+.7f} MHz; niepewnosc R_inf przeniesiona = {uR:.7f} MHz")
rem = res - dR
print(f"reszta bez stalych = {rem:+.7f} MHz = {rem/2466061413.187035:+.3e}; |rem| <= u ? {abs(rem) <= uR} -> P2 {'TAK' if abs(rem) <= uR else 'NIE'}")
print(f"w jednostkach u: {rem/uR:+.2f}; w sigma pomiaru (1e-5 MHz): {rem/1e-5:+.1f}")
