#!/usr/bin/env python3
# Audit 1003 POST HOC: emission mapping of the van Hoof / Karzas-Latter Gaunt factor.  Their eps_i is the LOWER electron energy
# (absorption, eta_i > eta_f); emission K -> K - E needs g_vH(eps = (K - E)/Ry, w = E/Ry).  1000, 1001 and 1003 used eps = K/Ry.
# Recomputes the reference for the grids of 1000 (g_1000), 1001 (g_F0, g_FM) and 1003 (Numerov, EBK) from their printed outputs.
import math, re
src = open('../section-1000/p1000.py').read().split('print("== H1000t')[0]
exec(src)
rows = {}
for line in open('../section-1001/out/p1001.txt'):
    m = re.match(r'\s+(\S+e[+-]\d+)\s+(0\.\d+)\s+\S+\s+\S+\s+\S+\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s', line)
    if m:
        ei, fr = float(m.group(1)), float(m.group(2))
        rows[(ei, fr)] = dict(old=float(m.group(3)), g1000=float(m.group(4)), F0=float(m.group(5)), FM=float(m.group(6)))
for line in open('out/p1003.txt'):
    m = re.match(r'\s+(\S+e[+-]\d+)\s+(0\.\d)\s+\S+\s+\S+\s+\S+\s+\S+\s+(\S+)\s+(\S+)\s', line)
    if m:
        rows.setdefault((float(m.group(1)), float(m.group(2))), {}).update(Num=float(m.group(3)), EBK=float(m.group(4)))
print(" eps_i   E/K    g_old(eps=K)  g_emis(eps=K-E)   1000/em   F0/em    FM/em    Num/em   EBK/em")
for (ei, fr) in sorted(rows):
    r = rows[(ei, fr)]
    ge = g_exact(ei * (1 - fr), ei * fr).real
    f = lambda k: f"{r[k]/ge:7.4f}" if k in r else "   -   "
    print(f" {ei:6.0e}  {fr:4.2f}  {r.get('old', float('nan')):10.5f}  {ge:12.5f}      {f('g1000')}  {f('F0')}  {f('FM')}  {f('Num')}  {f('EBK')}")
