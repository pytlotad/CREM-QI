"""Audit 1014: m alpha^6 block of positronium levels (Czarnecki, Melnikov, Yelkhovsky, PRA 59, 4316 (1999), hep-ph/9901394,
eqs. (91)-(93) for S states, eq. (C1) for P states).  Predictions from the engine's state before the change (out/p1014_before.txt)
and, if out/p1014_after.txt exists, the check of the engine change against the import.
Engine excess: in P triplets the engine's spin-orbit (2g - 1) and tensor (g/2)^2 use the measured g, so they already hold the part
of a_e beyond one loop (a2 = a_e - alpha/2pi) and the one-loop square; the import subtracts it so that the total is
m alpha^4 + m alpha^5 (one loop) + CMY m alpha^6.  Usage: python3 ana1014.py [after]"""
import math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
z3 = 1.2020569031595942; l2 = math.log(2.0); pi2 = math.pi**2

def rd(name):
    d = {}
    for line in open(os.path.join(HERE, 'out', name)):
        p = line.split()
        if p[0] == 'LINE': d[p[1]] = float(p[2])
        elif p[0] == 'CONST': d['alpha'] = float(p[2]); d['mc2'] = float(p[4]); d['g'] = float(p[6])
        else: d[p[0]] = float(p[1])
    return d

def H(n):  # Psi(n) + gamma_E
    return sum(1.0/k for k in range(1, n))

def s_aver6(n, a):
    return (1.0/(32*n**3))*(-math.log(a/n) - H(n) + 141.0/4*z3/pi2 + (137.0/6 - 68/pi2)*l2 + 1421/(27*pi2) - 2435.0/432
                           - 7.0/n + 17.0/(12*n*n) - 69.0/(16*n**3))

def s_hfs6(n, a):
    return (1.0/n**3)*(-5.0/24*(math.log(a/n) + H(n)) + 1367/(648*pi2) - 4297.0/3456 + (221.0/144 + 1/(2*pi2))*l2
                       - 53/(32*pi2)*z3 + 5.0/(8*n) - 85.0/(96*n*n))

def p6(n, S, J):
    if S == 0:
        b = 163.0/4320 + 23/(120.0*n*n) - 69/(512.0*n**3) - 1/(12.0*n)
    elif J == 2:
        b = -69/(512.0*n**3) + 559/(4800.0*n*n) - 169/(4800.0*n) + 20677.0/432000 - 3.0/80*l2 + 9*z3/(160*pi2) + 13/(128*pi2)
    elif J == 1:
        b = -69/(512.0*n**3) + 77/(320.0*n*n) - 25/(192.0*n) + l2/48 - z3/(32*pi2) - 179/(3456*pi2) + 493.0/17280
    else:
        b = -69/(512.0*n**3) + 119/(240.0*n*n) - 1/(3.0*n) - 923.0/4320 + l2/8 - 3*z3/(16*pi2) - 203/(576*pi2)
    return b/n**3

def state6(n, l, S, J, a):
    """CMY m alpha^6 coefficient (units m c^2 alpha^6) of state n^(2S+1)l_J"""
    if l == 0:
        return s_aver6(n, a) + (0.25 if S == 1 else -0.75)*s_hfs6(n, a)
    return p6(n, S, J)

LS = {0: -2.0, 1: -1.0, 2: 1.0}; S12 = {0: -4.0, 1: 2.0, 2: -0.4}

def excess(n, J, a, g):
    """engine P-triplet energy beyond strict one loop from the measured g (units m c^2 alpha^4 -> returned in m c^2)"""
    ae = g/2 - 1; a1 = a/(2*math.pi)
    inv = 1.0/(n**3*1*1.5*2)                       # 1/(n^3 l (l + 1/2)(l + 1)) at l = 1
    so = 2*(ae - a1)*a**4/8*inv*LS[J]              # (2g - 1)/2 m a^4/8 <r^-3> <L.S>
    te = ((1 + ae)**2 - (1 + 2*a1))*a**4/32*inv*S12[J]
    return so + te

def deltas(E):
    a, m = E['alpha'], E['mc2']; g = E['g']; m6 = m*a**6
    d = {}
    for n in (1, 2, 3):
        d['%d^3S1' % n] = m6*state6(n, 0, 1, 1, a)
        d['%d^1S0' % n] = m6*state6(n, 0, 0, 0, a)
    for n in (2, 3):
        d['%d^1P1' % n] = m6*state6(n, 1, 0, 1, a)
        for J in range(3):
            d['%d^3P%d' % (n, J)] = m6*state6(n, 1, 1, J, a) - m*excess(n, J, a, g)
    return d, m6

MEAS = [  # (line, value MHz, sigma MHz, citation)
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
UEV = 241.799242  # MHz per ueV

def lines(L):
    return {'1S-2S_oPs': L['1S-2S_oPs'], 'HFS1S': L['HFS1S'], 'HFS2S': L['HFS2S'], 'nu0': L['nu0'], 'nu1': L['nu1'],
            'nu2': L['nu2'], '2^3S1-2^1P1': L['2^3S1-2^1P1']}

def shifted(d):
    return {'1S-2S_oPs': d['2^3S1'] - d['1^3S1'], 'HFS1S': d['1^3S1'] - d['1^1S0'], 'HFS2S': d['2^3S1'] - d['2^1S0'],
            'nu0': d['2^3S1'] - d['2^3P0'], 'nu1': d['2^3S1'] - d['2^3P1'], 'nu2': d['2^3S1'] - d['2^3P2'],
            '2^3S1-2^1P1': d['2^3S1'] - d['2^1P1']}

def chi2(L):
    return sum(((L[k] - v)/s)**2 for k, v, s, _ in MEAS)

B = rd('p1014_before.txt'); d, m6 = deltas(B)
out = ['Ps: alpha^-1 %.9f, m c^2 alpha^6 = %.6f MHz, g %.12f' % (1/B['alpha'], m6, B['g'])]
for k in d:
    ex = ''
    if '^3P' in k:
        n, J = int(k[0]), int(k[-1]); ex = '  (CMY %+.6f, engine excess %+.6f)' % (m6*state6(n, 1, 1, J, B['alpha']), B['mc2']*excess(n, J, B['alpha'], B['g']))
    out.append('Delta %-6s %+.6f MHz = %+.6f ueV%s' % (k, d[k], d[k]/UEV, ex))
cen = lambda n: (d['%d^3P0' % n] + 3*d['%d^3P1' % n] + 5*d['%d^3P2' % n] + 3*d['%d^1P1' % n])/12
for n in (2, 3):
    out.append('centroid n = %d P: %+.6f MHz (engine part F); S centroid (aver) %+.6f MHz' % (n, cen(n), m6*s_aver6(n, B['alpha'])))
Lb = lines(B); sh = shifted(d); Lp = {k: Lb[k] + sh[k] for k in Lb}
out.append('lines (MHz): engine before -> predicted after (shift)')
for k in Lb:
    out.append('  %-12s %.4f -> %.4f (%+.4f MHz = %+.5f ueV)' % (k, Lb[k], Lp[k], sh[k], sh[k]/UEV))
out.append('vs measurement (residual before -> predicted, in sigma):')
for k, v, s, cit in MEAS:
    out.append('  %-12s %.4f(%.2f) %s: %+.4f (%+.2f sigma) -> %+.4f (%+.2f sigma)' % (k, v, s, cit, Lb[k] - v, (Lb[k] - v)/s, Lp[k] - v, (Lp[k] - v)/s))
out.append('chi2 over %d measurements: before %.2f -> predicted %.2f' % (len(MEAS), chi2(Lb), chi2(Lp)))
if len(sys.argv) > 1:
    A = rd('p1014_after.txt'); worst = 0.0
    for k in d:
        diff = (A[k] - B[k]) - d[k]; worst = max(worst, abs(diff))
        out.append('engine %-6s new - old %+.6f vs import %+.6f MHz (diff %+.1e)' % (k, A[k] - B[k], d[k], diff))
    La = lines(A)
    for k, v, s, cit in MEAS:
        out.append('  after %-12s %.4f: %+.4f MHz (%+.2f sigma) [%s]' % (k, La[k], La[k] - v, (La[k] - v)/s, cit))
    out.append('chi2 after %.2f;  max |engine change - import| %.2e MHz' % (chi2(La), worst))
text = '\n'.join(out); print(text)
open(os.path.join(HERE, 'out', 'ana1014.txt' if len(sys.argv) > 1 else 'pred1014.txt'), 'w').write(text + '\n')
