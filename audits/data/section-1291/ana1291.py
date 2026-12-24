"""Audit 1291: m alpha^7 logarithmic terms of positronium S levels (extension of import 24).
(a) m alpha^7 ln^2 alpha, all S states, both spins: Melnikov, Yelkhovsky, PLB 458, 143 (1999), hep-ph/9902276 v2 eq. (37)
      dE = -(499/15 + 7 s.s') m alpha^7 ln^2(alpha) / (32 pi n^3) delta_l0,  s.s' = 1 (triplet), -3 (singlet);
    = Adkins, Cassidy, Perez-Rios, Phys. Rep. 975, 1 (2022) eq. (17).
(b) m alpha^7 ln(1/alpha) of the ground-state HFS only (n = 1): Kniehl, Penin, PRL 85, 5094 (2000), hep-ph/0010159 eq. (3), (8)
      dE_hfs = C (alpha^3/pi) ln(1/alpha) * (7/12) m alpha^4,  C = 62/15 - (68/7) ln 2;
    = Phys. Rep. 975 eq. (18), (217/90 - (17/3) ln 2) m alpha^7 L / pi.  Split as the engine's S block: triplet +1/4, singlet -3/4.
Not imported: non-logarithmic m alpha^7 (incomplete in the literature), ln(1/alpha) of S centroids and of HFS n >= 2 (no formula
read), P states (no ln^2 term: delta_l0).
Predictions from out/p1291_before.txt; with argument 'after' also the engine change (out/p1291_after.txt) vs the import.
Usage: python3 -B ana1291.py [after]"""
import math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
l2 = math.log(2.0)

def rd(name):
    d = {}
    for line in open(os.path.join(HERE, 'out', name)):
        p = line.split()
        if p[0] == 'LINE': d[p[1]] = float(p[2])
        elif p[0] == 'CONST': d['alpha'] = float(p[2]); d['mc2'] = float(p[4]); d['g'] = float(p[6])
        else: d[p[0]] = float(p[1])
    return d

def coef7(n, S, a):
    """m alpha^7 coefficient (units m c^2 alpha^7) of n S state with spin S: ln^2 (all n) + HFS ln (n = 1)"""
    L = math.log(1.0/a); ss = 1.0 if S == 1 else -3.0
    c = -(499.0/15 + 7*ss)*L*L/(32*math.pi*n**3)
    if n == 1:
        c += (0.25 if S == 1 else -0.75)*(217.0/90 - 17.0/3*l2)*L/math.pi
    return c

STATES = ['1^3S1', '1^1S0', '2^3S1', '2^1S0', '3^3S1', '3^1S0', '2^1P1', '2^3P0', '2^3P1', '2^3P2', '3^1P1', '3^3P0', '3^3P1', '3^3P2']

def deltas(E):
    a, m = E['alpha'], E['mc2']; m7 = m*a**7
    d = {k: 0.0 for k in STATES}
    for n in (1, 2, 3):
        d['%d^3S1' % n] = m7*coef7(n, 1, a); d['%d^1S0' % n] = m7*coef7(n, 0, a)
    return d, m7

MEAS = [  # (line, value MHz, sigma MHz, citation) -- as ana1014.py
    ('nu0', 18501.02, 0.61, 'Gurung et al., PRL 125, 073002 (2020)'),
    ('nu0', 18499.65, math.hypot(1.20, 4.00), 'Hagena et al., PRL 71, 2887 (1993)'),
    ('nu1', 13012.42, math.hypot(0.67, 1.54), 'Hagena et al. 1993'),
    ('nu2', 8627.94, 0.95, 'Sheldon et al., PRL 131, 043001 (2023)'),
    ('nu2', 8624.38, math.hypot(0.54, 1.40), 'Hagena et al. 1993'),
    ('2^3S1-2^1P1', 11180.0, math.hypot(5, 4), 'Ley et al., Hyperfine Interact. 89, 327 (1994)'),
    ('1S-2S_oPs', 1233607216.4, 3.2, 'Fee et al., PRL 70, 1397 (1993)'),
    ('HFS1S', 203389.10, 0.74, 'Ritter et al., PRA 30, 1331 (1984)'),
    ('HFS1S', 203394.2, math.hypot(1.6, 1.3), 'Ishida et al., PLB 734, 338 (2014)'),
]
THEORY = {  # Phys. Rep. 975 (2022) Table 2 (MHz) -- teoria, nie odniesienie
    '1S-2S_oPs': 1233607222.12, 'HFS1S': 203391.69, 'HFS2S': 25424.67, '2^3S1-2^1P1': 11185.37,
    'nu0': 18498.25, 'nu1': 13012.41, 'nu2': 8626.71}
UEV = 241.799242  # MHz per ueV
H_C = 299792458.0*4.135667696e-15  # c h in eV m
def nm(f): return 299792458.0/(f*1e6)*1e9
def ev(f): return f*1e6*4.135667696e-15

def shifted(d):
    return {'1S-2S_oPs': d['2^3S1'] - d['1^3S1'], 'HFS1S': d['1^3S1'] - d['1^1S0'], 'HFS2S': d['2^3S1'] - d['2^1S0'],
            'nu0': d['2^3S1'] - d['2^3P0'], 'nu1': d['2^3S1'] - d['2^3P1'], 'nu2': d['2^3S1'] - d['2^3P2'],
            '2^3S1-2^1P1': d['2^3S1'] - d['2^1P1']}

def lines(L): return {k: L[k] for k in THEORY}
def chi2(L): return sum(((L[k] - v)/s)**2 for k, v, s, _ in MEAS)

B = rd('p1291_before.txt'); d, m7 = deltas(B); a = B['alpha']; L = math.log(1/a)
out = ['Ps: alpha^-1 %.9f, m c^2 alpha^7 = %.6f MHz, m alpha^7 L^2/pi = %.6f MHz, m alpha^7 L/pi = %.6f MHz'
       % (1/a, m7, m7*L*L/math.pi, m7*L/math.pi)]
out.append('per channel (MHz; p-Ps = n^1S0, o-Ps = n^3S1); P states unchanged:')
for k in STATES[:6]:
    out.append('  Delta %-6s %+.6f MHz = %+.6f ueV' % (k, d[k], d[k]/UEV))
hfs_ln = m7*(217.0/90 - 17.0/3*l2)*L/math.pi
out.append('  HFS 1S parts: ln^2 %+.6f, ln %+.6f MHz' % (m7*(-7.0/8)*L*L/math.pi, hfs_ln))
Lb = lines(B); sh = shifted(d); Lp = {k: Lb[k] + sh[k] for k in Lb}
out.append('lines: engine before -> predicted after (shift); [theory Phys. Rep. 975 Table 2 -- teoria, nie odniesienie]')
for k in Lb:
    out.append('  %-12s %.4f -> %.4f MHz (%+.4f MHz = %+.5f ueV) = %.9g nm = %.9g eV; [teoria %.2f: %+.3f MHz]'
               % (k, Lb[k], Lp[k], sh[k], sh[k]/UEV, nm(Lp[k]), ev(Lp[k]), THEORY[k], Lp[k] - THEORY[k]))
out.append('vs measurement (residual before -> predicted, in sigma):')
for k, v, s, cit in MEAS:
    out.append('  %-12s %.4f(%.2f) %s: %+.4f (%+.2f sigma) -> %+.4f (%+.2f sigma)'
               % (k, v, s, cit, Lb[k] - v, (Lb[k] - v)/s, Lp[k] - v, (Lp[k] - v)/s))
out.append('chi2 over %d measurements: before %.2f -> predicted %.2f' % (len(MEAS), chi2(Lb), chi2(Lp)))
out.append('validation rows [W] after: HFS 1s %.4f GHz, 1S-2S residual %.2f MHz, nu residuals %.5f %.5f %.5f GHz, '
           '2^3S1-2^1P1 %.4f GHz, o-Ps 2p->1s lines shift %+.2e eV'
           % (Lp['HFS1S']*1e-3, Lp['1S-2S_oPs'] - 1233607216.4, (Lp['nu0'] - 18499.65)*1e-3, (Lp['nu1'] - 13012.42)*1e-3,
              (Lp['nu2'] - 8624.38)*1e-3, Lp['2^3S1-2^1P1']*1e-3, -ev(d['1^3S1'])))
if len(sys.argv) > 1:
    A = rd('p1291_after.txt'); worst = 0.0
    for k in STATES:
        diff = (A[k] - B[k]) - d[k]; worst = max(worst, abs(diff))
        out.append('engine %-6s new - old %+.6f vs import %+.6f MHz (diff %+.1e)' % (k, A[k] - B[k], d[k], diff))
    out.append('max |engine - import| %.1e MHz' % worst)
    La = lines(A)
    for k, v, s, cit in MEAS:
        out.append('  after %-12s %.4f: %+.4f MHz (%+.2f sigma) [%s]' % (k, La[k], La[k] - v, (La[k] - v)/s, cit))
    out.append('chi2 after (engine): %.2f' % chi2(La))
print('\n'.join(out))
