"""Audit 1294: e- tau+ forecast from probe p1160 ("antitau,electron"), channels F = 0 / F = 1 separately; tau weak decay as the
boundary (290.3 fs, PDG 2024).  Usage: python3 -B ana1294.py"""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
EV = 4.135667696e-9  # eV per MHz
C_NM = 299792458.0e9  # nm/s
def rd(n):
    d = {}
    for line in open(os.path.join(HERE, 'out', n)):
        p = line.split()
        for i in range(0, len(p) - 1, 2):
            try: d[p[i]] = float(p[i + 1])
            except ValueError: pass
    return d
def three(f): return '%.6f MHz = %.6f nm = %.9f eV' % (f, C_NM/(f*1e6), f*EV)
d = rd('p1294_etau.txt'); B = d['binding_MHz']
out = ['e- tau+ (engine, g_tau = 2, no #25 / #26):']
out.append('  binding 1S %.6f MHz = %.6f eV (predicted 3288896159.0664525 MHz, rel %.1e)' % (B, B*EV, B/3288896159.0664525 - 1))
hfs = d['HFS_1S']
out.append('  HFS 1S %.6f MHz (pred 268.72-268.77; window 267.4-270.1): F = 1 U %+.6f, F = 0 U %+.6f MHz; = %.3f mm = %.4f ueV'
           % (hfs, d['U_1S_F1'], d['U_1S_F0'], C_NM/(hfs*1e6)*1e-6, hfs*EV*1e6))
out.append('  HFS 2S %.6f MHz; HFS 3S %.6f MHz' % (d['HFS_2S'], d['HFS_3S']))
lamb = d['F_2S'] - d['F_2P1/2']; fs = d['F_2P3/2'] - d['F_2P1/2']
out.append('  2S1/2 - 2P1/2 (engine own parts, no #25): %.6f MHz = %.4f ueV (estimate in prereg ~ +70 MHz, no rule)' % (lamb, lamb*EV*1e6))
out.append('  2P3/2 - 2P1/2: %.6f MHz' % fs)
for F, k in ((1, 'F1'), (0, 'F0')):
    f = 0.75*B + (d['F_2S'] + d['U_2S_' + k]) - (d['F_1S'] + d['U_1S_' + k])
    out.append('  1S-2S F = %d: %s' % (F, three(f)))
W = 6.582119569e-16/290.3e-15/EV  # MHz
out.append('weak decay width hbar/tau = %.1f MHz = %.4f meV: / HFS 1S = %.0f, / (2P3/2 - 2P1/2) = %.1f, / Lamb(engine) = %.0f'
           % (W, W*EV*1e3, W/hfs, W/fs, W/lamb))
out.append('orbits of 1S during tau life: %.0f (period 2 pi hbar n^3 / (2 B))' % (290.3e-15/(6.62607015e-34/(2*B*1e6*6.62607015e-34))))
c = open(os.path.join(HERE, 'out', 'p1294_etau.txt')).read() == open(os.path.join(HERE, 'out', 'p1294_taupos.txt')).read()
r2 = abs(B/3288896159.0664525 - 1) < 1e-9 and c
out.append('R2: %s (tau,positron = antitau,electron: %s)' % ('TAK' if r2 else 'NIE', c))
out.append('R3: %s' % ('TAK' if 267.4 <= hfs <= 270.1 else 'NIE'))
out.append('R4: %s' % ('TAK' if W > 100*hfs and W > 10*fs else 'NIE'))
print('\n'.join(out))
