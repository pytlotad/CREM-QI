# Audit 911 POST HOC (after results, not rules): reference 1S-2S with Sommerfeld k = j + 1/2 = 1 (Dirac for S1/2) vs L = 1/2 used as the target since 906;
# the model's line shifted by the reference difference; energy offsets R00 - R_ref of L = 1/2 states n 1 vs n 2.
__file__ = 'ana911.py'
exec(open('ana911.py').read().split('# --- 911 runs')[0])
for sp, M1, M2 in (('H', 1836.15267343, 1.0), ('P', 1.0, 1.0)):
    M = M1 + M2; mu = M1 * M2 / M
    for C, lab in ((137.0, 'C 137 (model)'), (137.035999177, 'C 137,036 (CODATA 2022)')):
        for L, ll in ((0.5, 'L 1/2 (cel 906-911)'), (1.0, 'k = j + 1/2 = 1 (Dirac S1/2)')):
            r1, r2 = Rref(mu, M, C, 1.0, L), Rref(mu, M, C, 2.0, L); f = ((-mu / 8 + r2) - (-mu / 2 + r1)) * HA_MHZ; d = f - REF[sp]
            pr(f"  {sp} {lab:24s} {ll:30s}: R(1S) {r1 * HA_MHZ:+,.1f} MHz, R(2S) {r2 * HA_MHZ:+,.1f} MHz; 1S-2S {f:,.1f} MHz = {2.99792458e11 / f:.6f} nm;"
               f" wobec pomiaru {d:+,.1f} MHz = {d / REF[sp]:+.3e} = {d / HA_MHZ * HA_EV * 1e6:+.3f} ueV")
pr("  odchylki energii stanow L = 1/2 (granice): wodor Z (1, 1/2) -7,972 ueV (910), (2, 1/2) -10,975 ueV (911), (2, 3/2) -0,199 ueV (910)")
