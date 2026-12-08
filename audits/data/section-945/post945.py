# Audit 945 POST HOC (after the results): H945r -- the 923 number +0,254 ueV is s^2 D00 - F_cl (engine target), not R00 - R_ref (911 gate target).
# Same R00 (ana923 and ana945 both: Eev column, linear k -> 0, linear q -> 0); difference = (s^2 - 1) R00 + (R_ref - F_cl).
import os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ana945.py')).read().split('RES = {}')[0])
eng = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', 'p912_proton_A.txt'))}
FB = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(D, '..', 'section-912', 'out', 'p912_proton_B.txt'))}
s2 = (137.0 / eng['alpha_inv']) ** 2; Fc = FB['F_n1_L1'] / HA_MHZ
F = {q: series('H', 'H', 'Z', 1, q) for q in QS}; R00 = lim(F, 'R0'); Rr = np.mean([F[q]['Rr'] for q in QS])
pr(f"  Z (1, 1/2): R00 - R_ref {UEV(R00 - Rr):+.4f} ueV | s^2 R00 - F_cl {UEV(s2 * R00 - Fc):+.4f} ueV (923: +0,254) | (s^2 - 1) R00 {UEV((s2 - 1) * R00):+.4f} + (R_ref - F_cl) {UEV(Rr - Fc):+.4f}")
