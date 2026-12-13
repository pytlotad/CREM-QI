#!/usr/bin/env python3
# Audit 1054 (A): Born statistics of the winner in the 2D guiding-field prototype (audit 773, block G, successful ends).
# Born: the winner is one of the start modes with P = w.  Rule: prereg1054.txt.
import os, re, math, sys
D = os.path.dirname(os.path.abspath(__file__)); S = os.path.join(D, '..', 'section-773')
starts = {}
for line in open(os.path.join(S, 'starts773.txt')):
    i, spec = line.split()
    starts[i] = [(int(a), int(b), float(w)) for a, b, w, _ in (x.split(':') for x in spec.split(';'))]
rows = []; blk = None
for line in open(os.path.join(S, 'out', 'ana773.txt')):
    if line.startswith('==='): blk = line[4:7].strip()
    m = re.match(r'\s+(\d\d)\s+\S+\s+\S+\s+\S+\s+\((-?\d+), (-?\d+)\)\s+\S+\s+\((-?\d+), (-?\d+)\)\s+\S+\s+\S+\s+([TN])\s+([TN])\s+([TN])', line)
    if m and blk == '(G)': rows.append((m.group(1), (int(m.group(4)), int(m.group(5))), m.group(7) == 'T'))
succ = [(i, w) for i, w, s in rows if s]
n = len(succ); ins = 0; heavy = 0; exp_heavy = 0.0; var = 0.0; logL = 0.0; zero = 0
for i, win in succ:
    st = starts[i]; wmap = {(a, b): w for a, b, w in st}; wtot = sum(wmap.values())
    p = wmap.get(win, 0.0) / wtot; ins += p > 0; zero += p == 0
    hv = max(st, key=lambda x: x[2]); heavy += (hv[0], hv[1]) == win
    pm = hv[2] / wtot; exp_heavy += pm; var += pm * (1 - pm)
    logL += math.log(p) if p > 0 else -math.inf
out = []; P = out.append
P('Audyt 1054 (A) -- statystyka Borna zwyciezcy w prototypie pola prowadzacego 2D (773, blok G, sukcesy)')
P('wiersze bloku G %d, sukcesy %d' % (len(rows), n))
P('zwyciezca wsrod modow startu: %d/%d (Born: %d/%d); zwyciezcy spoza startu (P_Born = 0): %d' % (ins, n, n, n, zero))
P('zwyciezca = mod o najwiekszej wadze: %d/%d; Born oczekuje %.2f +- %.2f (dwumianowo), odchylenie %.1f sigma' % (heavy, n, exp_heavy, math.sqrt(var), (heavy - exp_heavy) / math.sqrt(var)))
P('log-wiarygodnosc Borna sum ln w(zwyciezca): %s' % ('-inf (%d zwyciezcow z P = 0)' % zero if zero else '%.3f' % logL))
ok = (ins == n) and abs(heavy - exp_heavy) <= 2 * math.sqrt(var)
P('H1054a (Born w prototypie 2D): %s' % ('TAK' if ok else 'NIE'))
txt = '\n'.join(out) + '\n'; open(os.path.join(D, 'out', 'ana1054.txt'), 'w').write(txt); print(txt)
