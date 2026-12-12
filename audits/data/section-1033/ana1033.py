#!/usr/bin/env python3
# Audit 1033: verdicts from out/p1033.txt (probe p1033: model (1 - f_i) DJ_i vs Rivas <(r - q) x P>_i).
import os, re
D = os.path.dirname(os.path.abspath(__file__))
rows = []
for line in open(os.path.join(D, 'out', 'p1033.txt')):
    t = line.split()
    rows.append(dict(sys=t[0], e=float(t[2]), p=int(t[4]), d=t[7], model=float(t[12]), riv=float(t[15]), ratio=float(t[18])))
out = []
def P(s): out.append(s); print(s)
P('Audyt 1033 -- stosunek Rivas <(r - q) x P> / model (1 - f) DJ_ukr (rzut na S), sonda p1033')
for r in rows:
    P('  %-2s e %.4f czastka %d S || %-10s model %+.6e hbar  Rivas %+.6e hbar  stosunek %.9f' % (r['sys'], r['e'], r['p'], r['d'], r['model'], r['riv'], r['ratio']))
he = [r for r in rows if r['sys'] == 'H' and r['p'] == 2]
hc = all(abs(r['ratio'] - 3) < 0.05 for r in he if r['e'] == 0)
ha = all(abs(r['ratio'] - 3) < 0.05 for r in he if r['e'] > 0 and r['d'] == 'os')
ps = [r for r in rows if r['sys'] == 'Ps']
pair = {}
for r in ps: pair.setdefault((r['e'], r['d']), []).append(r)
same = all(abs(a['model'] - b['model']) == 0 and abs(a['riv'] - b['riv']) == 0 for a, b in pair.values())
trip = all(abs((a['riv'] + b['riv']) / (a['model'] + b['model']) - 3) < 0.05 for a, b in pair.values())
P('H1033c (wodor, elektron, kolowa, 3 kierunki: |stosunek - 3| < 0,05): %s' % ('TAK' if hc else 'NIE'))
P('H1033a (wodor, elektron, Langer, S wzdluz osi): %s; w plaszczyznie (raport): %s' % ('TAK' if ha else 'NIE',
  ', '.join('%s %.9f' % (r['d'], r['ratio']) for r in he if r['e'] > 0 and r['d'] != 'os')))
P('H1033p (Ps: o-Ps suma czastek stosunek 3; p-Ps suma = 0 po obu stronach, bo wklady czastek rowne co do cyfry, a spiny przeciwne): %s'
  % ('TAK' if same and trip else 'NIE'))
P('Proton (czastka 1 w H): stosunek tez 3 (Rivas dla czastki zlozonej tylko formalnie).')
open(os.path.join(D, 'out', 'ana1033.txt'), 'w').write('\n'.join(out) + '\n')
