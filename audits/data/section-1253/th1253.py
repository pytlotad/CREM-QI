# Audit 1253: muonium HFS theory (Eides, PLB 2019, arXiv:1812.10881: eq. (7) 4 463 302 872 (511)(70)(2) Hz at the LAMPF mass ratio
# eq. (4) 206.768 277 (24)) moved to another mass ratio with the leading sensitivity d ln nu / d ln r = -(1 - 3x/(1 + x)), x = m_e/m_mu
# (the r dependence of F(alpha, Z alpha, m_e/m_mu) ~ 1e-3 relative is neglected; disclosed).  Comparison with Liu et al. 1999: 4 463 302 765 (53) Hz.
import os, json
import mpmath as mp
mp.mp.dps = 30
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
TH, S_UNC, R_EX = mp.mpf(4463302872), mp.mpf(70), mp.mpf('206.768277')     # Hz; uncalculated terms; eq. (4)
MEAS, S_MEAS = mp.mpf(4463302765), mp.mpf(53)                             # Liu 1999
R_ENG = mp.mpf('1.883531627e-28') / mp.mpf('9.1093837139e-31')            # engine masses (particle_species, physical_constants)
J = json.load(open(os.path.join(D, '..', 'section-1252', 'out', 'kol1252.json'))); R_IND, S_IND = mp.mpf(J['r']), mp.mpf(J['sr'])
def th(r): x = 1 / r; return TH * (1 - (1 - 3 * x / (1 + x)) * (r / R_EX - 1))
def sig_r(r, sr): x = 1 / r; return TH * (1 - 3 * x / (1 + x)) * sr / r
R = {'r_eng': float(R_ENG), 'th_eng_Hz': float(th(R_ENG))}
P(f'r silnika {mp.nstr(R_ENG, 13)}; Delta nu_th(r silnika) = {mp.nstr(th(R_ENG), 13)} Hz (wobec r_ex {mp.nstr((R_ENG / R_EX - 1) * 1e9, 4)} ppb)')
for name, r, sr in (('r_niez (1252, Liu mu_mu/mu_p + CODATA 2022)', R_IND, S_IND), ('r_ex (Eides eq. 4, LAMPF)', R_EX, mp.mpf('0.000024'))):
    t = th(r); s = mp.sqrt(sig_r(r, sr) ** 2 + S_UNC ** 2 + S_MEAS ** 2); z = (t - MEAS) / s
    P(f'  {name}: r {mp.nstr(r, 12)}, Delta nu_th {mp.nstr(t, 13)} Hz, - pomiar {mp.nstr(t - MEAS, 5)} Hz, sigma {mp.nstr(s, 4)} Hz, z {mp.nstr(z, 3)}')
    R[name.split()[0]] = [float(t), float(s), float(z)]
P('kanaly: HFS = F = 1 - F = 0 (jeden przedzial)')
open(os.path.join(D, 'out', 'th1253.txt'), 'w').write('\n'.join(OUT) + '\n'); json.dump(R, open(os.path.join(D, 'out', 'th1253.json'), 'w'), indent=1)
