#!/usr/bin/env python3
# Audit 1060: U = -KAPPA * Rread from archived 888 / 889 runs (no runs). See prereg1060.txt.
import tarfile, re, os
D = os.path.dirname(os.path.abspath(__file__))
A888 = os.path.join(D, '../section-888/runs/runs888.tar.xz')
A889 = os.path.join(D, '../section-889/runs/runs889.tar.xz')
HA_MHZ = 6.579683920502e9; HC_EVNM = 1239.84198; HA_EV = 27.211386245988
CH = ['H_F0', 'H_F1', 'P_pPs', 'P_oPs']

def load(tf, name):
    s = tf.extractfile(name).read().decode().splitlines()
    kap = tdrag = None; summ = None; rows = []
    for l in s:
        if l.startswith('# 871'):
            kap = float(re.search(r'KAPPA (\S+)', l).group(1))
        elif l.startswith('# 882'):
            tdrag = float(re.search(r'TDRAG (\S+)', l).group(1))
        elif l.startswith('# 888 SUM'):
            summ = dict(zip(l.split()[3::2], map(float, l.split()[4::2])))
        elif not l.startswith('#') and l.strip():
            rows.append([float(x) for x in l.split()])
    return kap, tdrag, summ, rows

def win(rows, a, b):
    sel = [r for r in rows if a <= r[1] < b]
    n = len(sel)
    return n, sum(r[6] for r in sel) / n, sum(r[11] for r in sel) / n

def last20(rows):
    k = max(1, len(rows) // 5); sel = rows[-k:]
    return len(sel), sum(r[6] for r in sel) / len(sel), sum(r[11] for r in sel) / len(sel)

def mhz(x): return x * HA_MHZ

out = []
P = out.append
t8 = tarfile.open(A888); t9 = tarfile.open(A889)
P('# 1060: U = -KAPPA * Rread (cycle mean); windows per prereg1060')
P('## H1060w: -WgTD vs U1 - U2 (888)')
P('%-10s %5s %5s %14s %14s %14s %14s %11s %s' % ('run', 'n2', 'n1', 'U2', 'U1', 'U1-U2', '-WgTD', 'rel', 'ok'))
nw = 0; res = {}
for s in ['A4', 'A5', 'R4', 'A0']:
    for c in CH:
        kap, td, sm, rows = load(t8, 'runs/%s_%s.txt' % (s, c))
        n2, E2, R2 = win(rows, 0.8 * td, td); n1, E1, R1 = last20(rows)
        U2 = -kap * R2; U1 = -kap * R1
        mWg = -sm['WgTD']; rel = abs(mWg - (U1 - U2)) / abs(sm['WgTD'])
        ok = rel < 0.1; nw += ok
        res[(s, c)] = (E2, U2, E1, U1, sm)
        P('%-10s %5d %5d %14.6e %14.6e %14.6e %14.6e %11.4e %s' % (s + '_' + c, n2, n1, U2, U1, U1 - U2, mWg, rel, 'TAK' if ok else 'NIE'))
P('H1060w (GLOWNA W): %d/16 -> %s' % (nw, 'TAK' if nw == 16 else 'NIE'))
P('')
P('## H1060h: line history, L = E(n2) - E(n1); dyn = 888 A4, stat = 889')
nh = 0; stat = {}
for c in CH:
    st = {}
    for n in (1, 2):
        kap, td, sm, rows = load(t9, 'runs/%s_n%d.txt' % (c, n))
        k, E, R = last20(rows); st[n] = (E, -kap * R)
    stat[c] = st
    E2, U2, E1, U1, sm = res[('A4', c)]
    Ld = E2 - E1; Ls = st[2][0] - st[1][0]
    LdU = (E2 + U2) - (E1 + U1); LsU = (st[2][0] + st[2][1]) - (st[1][0] + st[1][1])
    DE = Ld - Ls; DEU = LdU - LsU; ok = abs(DEU) < 0.1 * abs(DE); nh += ok
    P('%-6s L_dyn %.10f  L_stat %.10f  D_E %+.4e Ha (%+.3f MHz)  D_EU %+.4e Ha (%+.3f MHz)  |D_EU/D_E| %.4f %s' % (
        c, Ld, Ls, DE, mhz(DE), DEU, mhz(DEU), abs(DEU / DE), 'TAK' if ok else 'NIE'))
    P('       dU line: dyn %+.4e Ha (%+.3f MHz), stat %+.4e Ha (%+.3f MHz)' % (U2 - U1, mhz(U2 - U1), st[2][1] - st[1][1], mhz(st[2][1] - st[1][1])))
P('H1060h (GLOWNA H): %d/4 -> %s' % (nh, 'TAK' if nh == 4 else 'NIE'))
P('')
P('## H1060m (raport): |U| on locks vs E_f(end), debt 2.3e-7')
for c in CH:
    E2, U2, E1, U1, sm = res[('A4', c)]
    P('%-6s U stat n1 %+.4e n2 %+.4e | dyn n2 %+.4e n1 %+.4e | Ef(end A4) %+.4e Lret %.4e  (U stat n1 = %.3f MHz = %.4f ueV)' % (
        c, stat[c][1][1], stat[c][2][1], U2, U1, sm['Ef'], sm['Lret'], mhz(stat[c][1][1]), stat[c][1][1] * HA_EV * 1e6))
print('\n'.join(out))
