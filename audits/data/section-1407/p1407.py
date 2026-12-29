# Audit 1407: offline check of candidate "radiation reaction only from downward components (rule Q filter) + field account" for 2P.
# Fill time of the account t_fill = Delta E / P_down for 2P -> 1S, P_down = (4/(3c^3)) w^4 |c_co|^2 (one co-rotating harmonic, tau = 1),
# |c_co|^2 = (X + Y)^2 / 8 for the orbit (a, e); variants: (H) own 2P orbit at its own frequency (Langer L 3/2, circle L 2),
# (W) own orbit amplitude at the transition frequency, (B1-B3) rule-B midpoint torus (n_m 1.5, L_m 1) at the transition frequency with
# three normalizations of |c|^2: per 2p state (B1), sum from 1s = 3 x per 2p state (B2, as in 1406), geometric mean of both ends (B3),
# (Q) control: QM element |<1s|r|2p m>|^2 summed over m = 2^15/3^10 * 3, per initial m /3 (theory, not reference: formula check).
# Lock margin: U0 / (P_down / w_orb) and U0 / P_down * (p v) with U0 = |KAPPA| of the base lines (H 2e-7, Ps 4e-6).
# Scaling with reduced mass mu: lengths 1/mu, energies and frequencies mu, P ~ w^4 d^2 ~ mu^2, t_fill ~ 1/mu.
import math
from scipy.special import jv, jvp
C = 137.0; AU = 2.4188843265857e-17   # C as in the prototype lines (C=137)
MEAS, DMEAS = 1.600, 0.004            # ns, hydrogen 2p lifetime, Bickel, Goodman 1966 (as in prereg 1404)
CH = (('H_F0', 0.99945567942476277, 2e-7), ('H_F1', 0.99945567942476277, 2e-7), ('Ps_p', 0.5, 4e-6), ('Ps_o', 0.5, 4e-6))

def S_co(a, e):
    if e == 0: return (a + a) ** 2 / 8.0
    X = 2 * a * jvp(1, e); Y = 2 * a * math.sqrt(1 - e * e) / e * jv(1, e)
    return (X + Y) ** 2 / 8.0

out = []
SQ = 2 ** 15 / 3 ** 10 * 3   # sum_m |<2p m|r|1s>|^2 (teoria)
for ch, mu, U0 in CH:
    dE = 0.375 * mu; w21 = dE; worb = mu / 8.0; scale = 1.0 / mu
    var = []
    for name, (n, L), w, k in (('H  wlasna orbita L 3/2 (e 0,661), czestosc orbity', (2, 1.5), worb, 1.0),
                               ('H  wlasna orbita L 2 (kolo), czestosc orbity', (2, 2.0), worb, 1.0),
                               ('W  wlasna orbita L 3/2, czestosc przejscia', (2, 1.5), w21, 1.0),
                               ('B1 srodek n 1,5 L 1, koniec 2p (|c|^2 = na stan 2p)', (1.5, 1.0), w21, 1.0),
                               ('B2 srodek, koniec 1s (|c|^2 = suma z 1s, /3 na stan 2p)', (1.5, 1.0), w21, 1.0 / 3.0),
                               ('B3 srodek, srednia geometryczna koncow (/sqrt 3)', (1.5, 1.0), w21, 1.0 / math.sqrt(3.0))):
        a = n * n * scale; e = math.sqrt(1 - (L / n) ** 2)
        P = 4.0 / (3.0 * C ** 3) * w ** 4 * S_co(a, e) * k
        var.append((name, P))
    Pq = 4.0 / (3.0 * C ** 3) * w21 ** 4 * SQ / 3.0 * scale ** 2
    out.append('%s (mu %.6f, U0 %.0e):' % (ch, mu, U0))
    for name, P in var + [('Q  kontrola: element QM (teoria), czestosc przejscia', Pq)]:
        t = dE / P * AU * 1e9
        out.append('   %-52s P_down %.4e Ha/j.a.  t_fill %.4f ns  (/ 1,600 = %.3f)  zapas U0/(P/w_orb) %.1f  U0*pv/P %.1f' %
                   (name, P, t, t / MEAS, U0 / (P / worb), U0 * (mu * 0.25) / P))
    res = [abs(dE / P * AU * 1e9 / MEAS - 1) <= 0.10 for _, P in var]
    out.append('   H1407 (wariant H, W lub B w 10 %% od 1,600 ns): %s' % ('TAK' if any(res) else 'NIE'))
    out.append('   H1407z (zapas blokady > 1 we wszystkich wariantach -> 2P stoi bez reguly przeskoku): %s' %
               ('TAK' if all(U0 / (P / worb) > 1 for _, P in var) else 'NIE'))
print('\n'.join(out))
