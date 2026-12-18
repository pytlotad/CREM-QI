# Audit 1128: level reading for n = 1 (generalised 1112 reading: k = mu / n^3, PR(n, L, m1)); deviation from Sommerfeld (= Dirac at k = L) + proton term.
# A24 / A26 = unpacked runs of 1124 / 1126.  Window 2e4 - 5e4 (sin^4).  Rules H1128k, g, s (prereg1128.txt).
import os, math, numpy as np
D0 = os.path.dirname(os.path.abspath(__file__))
p = os.path.join(D0, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; os.environ.setdefault('A11', ''); exec(s[s.index('import os'):s.index('# (1) shift runs')])
A24, A26 = os.environ['A24'], os.environ['A26']; pr = lambda t: print(t, flush=True); MHZ = 4.135667696e-3; PAR = 2466061413.187035   # MHz, Parthey et al. 2011
def rdn(path, n, L0):
    c = cols(path); J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); b = slice(2, 22); k = mu / n ** 3; dE, dJ = c['EJa'] - c['EJi'], c['dJc']; cm = (dE - dE[b].mean()) - k * (dJ - dJ[b].mean())
    return dict(t=c['t'], D=HA * (c['EJs'] + mu / (2 * J * J) + k * c['m1'] * c['Phi1'] / (2 * math.pi) - cm), pr=PR(n, L0, c['m1']), ok=c['ok'])
fine = lambda n, Jr, L: HA * float(ES(Jr, L) + mpf(mu) / (2 * n * n))
G = {}
for lab, d, nm, n, Jr, L in (('2P1/2 (1124 N)', A24, 'N', 2, 1, 1.), ('1S jako L 1, MS2 +1/2 (1126 C1P)', A26, 'C1P', 1, 0, 1.), ('1S jako L 1, MS2 -1/2 (1126 C1M)', A26, 'C1M', 1, 0, 1.), ('2S jako L 1, MS2 +1/2 (1126 S2P)', A26, 'S2P', 2, 1, 1.)):
    dv = {}
    for ch in ('F0', 'F1'):
        r = rdn(os.path.join(d, f'{nm}_{ch}.txt'), n, L); dv[ch] = av(r, 'D', 2e4, 5e4) - fine(n, Jr, L) - r['pr']
    m = (dv['F0'] + dv['F1']) / 2; G[nm] = m
    pr(f"{lab}: odchylka od Sommerfelda (k = L) + czlon protonu: F0 {dv['F0']:+.3f}, F1 {dv['F1']:+.3f} MHz; srednia {m:+.3f} MHz = {m * MHZ:+.4f} ueV; czesc Sommerfelda {fine(n, Jr, L):+.1f} MHz")
dd = G['S2P'] - G['C1P']; pr(f"1S - 2S (wariant b, srodek, bez QED): wklad ponad Sommerfelda/Diraca {dd:+.3f} MHz = {dd * MHZ:+.4f} ueV = {dd / PAR:+.2e} wzgledem 1S - 2S (Parthey i in. 2011, 2 466 061 413,187035 MHz)")
pr(f"dla skali: import Darwina 1S w silniku 175 085 MHz (Model.md)")
H = {'k': abs(G['N']) <= 1, 'g': abs(G['C1P']) <= 10, 's': abs(G['S2P']) <= 10}
for q in 'kgs': pr(f"H1128{q}: {'TAK' if H[q] else 'NIE'}")
