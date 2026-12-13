#!/usr/bin/env python3
# Audit 1061: split of dU/dt (motion / decay G / clock P / write / jump) from local1061 DUDT 1 runs.  See prereg1061.txt.
import sys, os, re, tarfile
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out/runs')
LOG = sys.argv[1] if len(sys.argv) > 1 else None
HA_MHZ = 6.579683920502e9
CH = ['H_F0', 'H_F1', 'P_pPs', 'P_oPs']
out = []; P = out.append
P('# 1061: dU/dt split, 888 A4 + DUDT 1')
# H1061k
nk = 0
if LOG:
    lg = open(LOG).read(); nid = len(re.findall(r'IDENT', lg)); P('controls C1-C3 (DUDT0 and DUDT1 data): %d/6 IDENT' % nid); nk += (nid == 6)
t8 = tarfile.open(os.path.join(D, '../section-888/runs/runs888.tar.xz')); nd = 0
for c in CH:
    a = [l for l in t8.extractfile('runs/A4_%s.txt' % c).read().decode().splitlines() if not l.startswith('#')]
    b = [l for l in open(os.path.join(O, 'A4_%s.txt' % c)).read().splitlines() if not l.startswith('#')]
    same = a == b; nd += same; P('A4_%s data lines vs archive 888: %s (%d / %d lines)' % (c, 'IDENT' if same else 'ROZNE', len(a), len(b)))
P('H1061k: %s' % ('TAK' if nk and nd == 4 else 'NIE'))
P('')
S = {}; CYC = {}
for c in CH:
    S[c] = {}; CYC[c] = []
    for l in open(os.path.join(O, 'A4_%s.txt' % c)):
        if l.startswith('# 1061 SUM'):
            w = l.split(); iv = int(w[3]); S[c][iv] = dict(zip(w[4::2], map(float, w[5::2])))
        elif l.startswith('# 1061 CYC'):
            w = l.split(); CYC[c].append([float(x) for x in w[3:]])
P('## sums (Ha); iv 0: t < TDRAG, iv 1: t >= TDRAG')
for c in CH:
    for iv in (0, 1):
        s = S[c][iv]
        P('%-6s iv %d dUtot %+.6e dM %+.6e dW %+.6e dJ %+.6e G %+.6e P %+.6e Wfull %+.6e Wg %+.6e' % (c, iv, s['dUtot'], s['dM'], s['dW'], s['dJ'], s['G'], s['P'], s['Wfull'], s['Wg']))
P('')
P('## H1061z closure (iv 1)')
nz = 0
for c in CH:
    s = S[c][1]; r1 = abs(s['dM'] - (-s['Wfull'] + s['G'] + s['P'])) / abs(s['Wfull']); r2 = abs(s['dUtot'] - (s['dM'] + s['dW'] + s['dJ']))
    ok = r1 < 1e-3 and r2 < 1e-12; nz += ok
    P('%-6s |dM-(-Wfull+G+P)|/|Wfull| %.3e  |dUtot-(dM+dW+dJ)| %.3e  %s' % (c, r1, r2, 'TAK' if ok else 'NIE'))
P('H1061z: %d/4 -> %s' % (nz, 'TAK' if nz == 4 else 'NIE'))
P('')
P('## H1061c (GLOWNA C): dominant term, |Wfull - X| < 0.1 |Wfull| (iv 1)')
nc = 0
for c in CH:
    s = S[c][1]; Wf = s['Wfull']; X = {'G': s['G'], 'P': s['P'], 'W': s['dW'], 'J': s['dJ']}
    dom = [k for k, v in X.items() if abs(Wf - v) < 0.1 * abs(Wf)]
    nc += dom == ['P']
    P('%-6s Wfull %+.6e  X/Wfull: G %+.4f P %+.4f W %+.4f J %+.4f  (G+P+W+J-dUtot)/Wfull %.6f  dominant %s' % (
        c, Wf, X['G'] / Wf, X['P'] / Wf, X['W'] / Wf, X['J'] / Wf, (sum(X.values()) - s['dUtot']) / Wf, ','.join(dom) or 'brak'))
P('H1061c (GLOWNA C, P dominujacy): %d/4 -> %s' % (nc, 'TAK' if nc == 4 else 'NIE'))
P('')
P('## H1061o (raport): clip and pre-TDRAG')
for c in CH:
    s1 = S[c][1]; s0 = S[c][0]
    P('%-6s after: Wfull - Wg %+.6e (clipped work)  before: G %+.4e P %+.4e W %+.4e Wfull %+.4e dUtot %+.4e' % (
        c, s1['Wfull'] - s1['Wg'], s0['G'], s0['P'], s0['dW'], s0['Wfull'], s0['dUtot']))
P('')
P('## H1061s (raport): mean rates on locks (Ha / time unit; per cycle in MHz)')
for c in CH:
    rows = CYC[c]; T = [r[1] for r in rows]
    dur = [T[i] - T[i - 1] for i in range(1, len(T))]; rr = rows[1:]
    for name, sel in (('n2 [24000,30000)', [i for i, r in enumerate(rr) if 24000 <= r[1] - dur[i] and r[1] < 30000]),
                      ('n1 last 20%', list(range(len(rr) - len(rr) // 5, len(rr))))):
        tt = sum(dur[i] for i in sel); m = lambda j: sum(rr[i][j] for i in sel) / tt; pc = tt / len(sel)
        P('%-6s %-16s cycles %4d T %.3f  G %+.4e P %+.4e W %+.4e M %+.4e Wfull %+.4e  | per cycle MHz: G %+.2f P %+.2f W %+.2f Wfull %+.2f' % (
            c, name, len(sel), pc, m(5), m(6), m(3), m(2), m(7), m(5) * pc * HA_MHZ, m(6) * pc * HA_MHZ, m(3) * pc * HA_MHZ, m(7) * pc * HA_MHZ))
print('\n'.join(out))
