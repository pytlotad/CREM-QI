# Audit 1354: S3 coherence of the chi field after capture on the circular orbit (mean cch in the last 20 % of cycles; archives of local1325, empty field)
# and the per-revolution chi phase increment under spinor variants; S4 consistency condition of 1125 (n - L - 1/2 + sum m_s integer) at n = 1, L = 1.
# python3 -B ana1354.py -> out/ana1354.txt.  ENV: NOWRITE.
import os, math, tarfile, numpy as np
from fractions import Fraction as Fr
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
SRC = [('section-1347/runs/runs1347.tar.xz', ('G10_H_F0.txt', 'G10_H_F1.txt', 'G10_Ps_o.txt', 'G10_Ps_p.txt')),
       ('section-1338/runs/runs1338.tar.xz', ('L95_H_F0_u10.txt', 'L95_H_F1_u10.txt')), ('section-1335/runs/runs1335_Ps.tar.xz', ('L95_Ps_o.txt', 'L95_Ps_p.txt'))]
P('== S3: spojnosc chi po wychwycie (sredni cch w ostatnich 20 % cykli; prog 0,8)'); S3 = {}
for tp, names in SRC:
    with tarfile.open(os.path.join(DD, '..', tp)) as tf:
        for m in tf.getmembers():
            n = os.path.basename(m.name)
            if n not in names: continue
            ls = tf.extractfile(m).read().decode().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
            a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = lambda h: a[:, hd.index(h)]
            J = c('J_tot') + c('Lcm') * c('dtheta-2pi') / (2 * math.pi); k0 = int(0.8 * len(a)); ch = 'H' if '_H_' in n else 'Ps'
            mc = float(np.mean(c('cch')[k0:])); ok = mc >= 0.8; S3.setdefault(ch, []).append(ok)
            P(f'  {tp.split("/")[0]} {n:18s} J koniec {J[-1]:.5f}; dpr na obieg sr. {np.mean(c("dpr")[k0:]):+.5f}; nT sr. {np.mean(c("nT")[k0:]):.2f}; '
              f'cch sr. {mc:.4f} (min {c("cch")[k0:].min():.4f}, max {c("cch")[k0:].max():.4f}) -> {"spojne" if ok else "niespojne"}')
P('  arytmetyka przyrostu fazy chi na obieg kola (J_r = 0, dwa kroki Maslowa -pi/2), w jednostkach pi, mod 2:')
for lab, s in (('Ps teraz (bez spinora)', 0), ('wodor m_s +1/2 (SPHI)', Fr(1, 2)), ('Ps SPHI obu: o-Ps (+1/2, +1/2)', 1), ('Ps SPHI obu: (-1/2, -1/2)', -1),
               ('Ps SPHI obu: p-Ps (+1/2, -1/2)', 0), ('Ps SPHI jednej czastki m_s +1/2', Fr(1, 2))):
    d = (-1 + 2 * s) % 2; P(f'    {lab:34s}: -1 + 2 sum m_s = {-1 + 2 * s} -> {d} pi mod 2 pi ({"spojne (0)" if d == 0 else "naprzemienne slady"})')
P('== S4: warunek 1125 n - L - 1/2 + suma m_s calkowite przy n = 1, L = 1')
S4 = {}
for lab, ss in (('wodor F = 0 / F = 1 (m_s elektronu +-1/2)', (Fr(1, 2), Fr(-1, 2))), ('o-Ps (suma +-1)', (1, -1)), ('p-Ps (suma 0)', (0,))):
    v = [1 - 1 - Fr(1, 2) + s for s in ss]; ok = all(x.denominator == 1 for x in map(Fr, v)); S4[lab] = ok
    P(f'  {lab:40s}: ' + ', '.join(str(x) for x in v) + f' -> {"TAK" if ok else "NIE"}')
P(f'S3: wodor {"TAK" if all(S3.get("H", [False])) else "NIE"} ({len(S3.get("H", []))} biegow), Ps {"TAK" if all(S3.get("Ps", [False])) else "NIE"} ({len(S3.get("Ps", []))} biegow)')
P('S4: ' + '; '.join(f'{k}: {"TAK" if v else "NIE"}' for k, v in S4.items()))
P('kanaly: wodor F = 0, F = 1; Ps o-Ps, p-Ps -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1354.txt'), 'w').write('\n'.join(OUT) + '\n')
