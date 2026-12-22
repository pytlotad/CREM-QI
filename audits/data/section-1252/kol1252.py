# Audit 1252: m_mu/m_e independent of the muonium HFS theory (breaking the circle of 1161): r = (g_mu/g_e) (mu_e/mu_p) / (mu_mu/mu_p),
# mu_mu/mu_p from the two high-field Zeeman lines of muonium (Liu et al., PRL 82, 711 (1999); free-muon ratio, bound-state g corrections
# applied by the authors), no HFS theory.  Propagation to the Fermi energy nu_F ~ (m_e/m_mu) (1 + m_e/m_mu)^-3.
import os, json
import mpmath as mp
mp.mp.dps = 30
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
MUMU_P, S_MUMU_P = mp.mpf('3.18334513'), mp.mpf('0.00000039')       # Liu 1999
MUE_P = mp.mpf('658.21068789')                                       # |mu_e/mu_p|, CODATA 2022 (uncertainty 0.3 ppb, neglected)
GE = mp.mpf('2.00231930436092')                                      # |g_e|, CODATA 2022
GMU = mp.mpf('2.00233184123')                                        # |g_mu| as in the engine (1160); a_mu uncertainty ~1e-10, neglected
R_ENG, R_COD = mp.mpf('206.768282702'), mp.mpf('206.7682827')        # engine (1160 probe); CODATA 2022 recommended (uses Mu HFS theory)
S_COD = mp.mpf('0.0000046')
NU_HFS, RES = mp.mpf('4463.302765'), mp.mpf('0.9000')                # MHz: Liu 1999; engine residual (1160)
r = (GMU / GE) * MUE_P / MUMU_P; sr = r * S_MUMU_P / MUMU_P
x = 1 / r; sens = -(1 - 3 * x / (1 + x))                             # d ln nu_F / d ln r
dnu = abs(sens) * sr / r * NU_HFS
P(f'r_niez = m_mu/m_e = {mp.nstr(r, 12)} +- {mp.nstr(sr, 2)} ({mp.nstr(sr / r * 1e9, 3)} ppb)')
P(f'czulosc d ln nu_F / d ln r = {mp.nstr(sens, 6)}; niepewnosc nu_F z r_niez: {mp.nstr(dnu * 1e3, 4)} kHz')
P(f"L1 (GLOWNA): niepewnosc {mp.nstr(dnu, 3)} MHz <= 0,1 x |reszta HFS| = {mp.nstr(RES / 10, 3)} MHz -> {'TAK' if dnu <= RES / 10 else 'NIE'}")
z = (r - R_COD) / mp.sqrt(sr ** 2 + S_COD ** 2)
P(f'L2: r_niez - r_CODATA = {mp.nstr(r - R_COD, 4)} ({mp.nstr((r - R_COD) / R_COD * 1e9, 4)} ppb), z = {mp.nstr(z, 3)} -> {"zgodne" if abs(z) <= 2 else "niezgodne"}')
d_eng = (r - R_ENG) / R_ENG; P(f'raport: r_niez wobec silnika {mp.nstr(d_eng * 1e9, 4)} ppb -> zmiana nu_F {mp.nstr(sens * d_eng * NU_HFS * 1e3, 4)} kHz')
P('kanaly: HFS mionu = F = 1 - F = 0 (oba kanaly jednym przedzialem); r nie zalezy od kanalu')
open(os.path.join(D, 'out', 'kol1252.txt'), 'w').write('\n'.join(OUT) + '\n')
json.dump({'r': float(r), 'sr': float(sr)}, open(os.path.join(D, 'out', 'kol1252.json'), 'w'))
