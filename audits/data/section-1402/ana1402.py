# Audit 1402: darkness of the stationary state in the base program local1325 (line from 901).  Z1 code + headers, Z2 / Z3 from FEM columns.
import tarfile, io, re, os
D = '/home/teddy/Projekty/CREM-QI/audits/data/'
src = open(D + 'section-1325/local1325.cpp').read()
out = []
z1a = all(k not in src for k in ('TSEED', 'OMACT', 'RR == 6')) and re.search(r'"RADW"|RADW\b(?!C)', src) is None
out.append('Z1a: w local1325.cpp brak RADW / TSEED / OMACT / RR == 6: %s' % z1a)

RUNS = [('H_F0', 'section-1325/runs/runs1325_H.tar.xz', 'runs/R_H_F0.txt'),
        ('H_F1', 'section-1325/runs/runs1325_H.tar.xz', 'runs/R_H_F1.txt'),
        ('Ps_p', 'section-1325/runs/runs1325_Ps.tar.xz', 'runs/R_Ps_p.txt'),
        ('Ps_o', 'section-1325/runs/runs1325_Ps.tar.xz', 'runs/R_Ps_o.txt')]
HDR = [('1400 Ps_p', 'section-1400/runs/runs1400_p.tar.xz', 'runs/W90_Ps_p.txt'),
       ('1400 Ps_o', 'section-1400/runs/runs1400_o.tar.xz', 'runs/W90_Ps_o.txt')]

def header_ok(hl):
    s = '\n'.join(hl)
    ok = ('# 875 LL 1' in s) and ('# 895 XRET 1.000' in s) and ('# 899 SRET 1.000' in s) and ('# 900 SAVG 1' in s)
    ok = ok and ('# 877 RR' not in s) and ('# 882 RR' not in s)
    cols = [l for l in hl if l.startswith('# k t ')][0].split()[1:]
    ok = ok and ('Jr' in cols)          # RCLK on -> OMEGA 0 enforced by the program (exit 4 otherwise)
    return ok, cols

z1b = True
for name, ar, mem in HDR:
    with tarfile.open(D + ar) as tf:
        f = io.TextIOWrapper(tf.extractfile(mem), encoding='utf-8')
        hl = []
        for l in f:
            if l.startswith('#'): hl.append(l.rstrip('\n'))
            elif len(hl) > 3: break
    ok, _ = header_ok(hl)
    z1b &= ok
    out.append('Z1b naglowek %-10s LL 1, XRET 1, SRET 1, SAVG 1, bez RR, RCLK (OMEGA 0): %s' % (name, ok))

z2 = z3 = True
for name, ar, mem in RUNS:
    with tarfile.open(D + ar) as tf:
        f = io.TextIOWrapper(tf.extractfile(mem), encoding='utf-8')
        hl = []; rows = []; cols = None
        for l in f:
            if l.startswith('#'):
                hl.append(l.rstrip('\n'))
                if l.startswith('# k t '): cols = l.split()[1:]
                continue
            p = l.split()
            if cols and len(p) == len(cols): rows.append(p)
    ok, _ = header_ok(hl)
    z1b &= ok
    ix = {c: i for i, c in enumerate(cols)}
    h = len(rows) // 2
    W = rows[h:]
    g = lambda r, c: float(r[ix[c]])
    sWL = sum(g(r, 'WL') for r in W); aWL = sum(abs(g(r, 'WL')) for r in W)
    sWS = sum(g(r, 'WS') for r in W); sWp = sum(g(r, 'Wp') for r in W); sWX = sum(abs(g(r, 'WX')) for r in W)
    sWc = sum(g(r, 'Wc') for r in W)
    E0 = g(W[0], 'E'); E1 = g(W[-1], 'E'); n = len(W)
    rS = abs(sWL + sWS) / aWL; rE = abs(E1 - E0) / abs(sWL); rp = abs(sWp) / aWL
    c2 = rS <= 1e-2 and rE <= 1e-2; c3 = rp <= 0.1
    z2 &= c2; z3 &= c3
    out.append('%s: header %s; obiegi w oknie %d (t %.4g - %.4g)' % (name, ok, n, g(W[0], 't'), g(W[-1], 't')))
    out.append('   sum WL %+.6e (na obieg %+.4e, |E| %.6f -> %.3e |E| na obieg); sum WS %+.6e; |WL+WS|/sum|WL| %.3e' %
               (sWL, sWL / n, abs(E0), abs(sWL / n / E0), sWS, rS))
    out.append('   E okna %.10f -> %.10f, |dE|/|sum WL| %.3e;  sum Wp %+.4e, |Wp|/sum|WL| %.3e;  sum|WX|/sum|WL| %.3e;  sum Wc %+.4e' %
               (E0, E1, rE, sWp, rp, sWX / aWL, sWc))
    out.append('   Z2 %s  Z3 %s' % (c2, c3))
out.append('Z1 (a i b): %s' % ('TAK' if z1a and z1b else 'NIE'))
out.append('Z2 (GLOWNA): %s' % ('TAK' if z2 else 'NIE'))
out.append('Z3: %s' % ('TAK' if z3 else 'NIE'))
out.append('kanaly: wodor F = 0, F = 1, p-Ps, o-Ps -- kazdy osobno')
print('\n'.join(out))
