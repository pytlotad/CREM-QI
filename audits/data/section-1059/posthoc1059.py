# Audit 1059 POST HOC (after out/ana1059.txt): split and centroid from the settled series k 1, 2 only (k 0.5 not settled: dr > 1e-6).
import os, numpy as np
D = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(D, 'ana1059.py')).read(); src = src[:src.index("S = {('Z', 0)")]
__file__ = os.path.join(D, 'ana1059.py'); exec(src)
E = {}
for arm, ch in (('Z', 'Z'), ('H5', 'F0'), ('H3', 'F0'), ('H5', 'F1'), ('H3', 'F1')):
    E[(arm, ch)] = {kt: meas(kt, raw(arm, nm35(ch, kt)).decode().splitlines(), 3, 2.5, v)['Ek'] for kt, v in KT}
x2 = lambda d: 2 * d['k10'] - d['k20']   # linear k -> 0 from k 1, 2 only
for ch in ('F0', 'F1'):
    e5, p5 = cl(raw('H5', nm35(ch, 'k10'))); e3, p3 = cl(raw('H3', nm35(ch, 'k10'))); pred = 25 / 24 * (e5 - e3) + (p5 - p3)
    d = x2(E[('H5', ch)]) - x2(E[('H3', ch)]); print(f"{ch}: Delta(k 1,2 -> 0) {MHZ(d):.4f} MHz / pred {MHZ(pred):.4f} = {d / pred:.6f}")
EZ = x2(E[('Z', 'Z')]); E5 = (x2(E[('H5', 'F0')]) + x2(E[('H5', 'F1')])) / 2; E3 = (x2(E[('H3', 'F0')]) + x2(E[('H3', 'F1')])) / 2
m = MHZ(E5 - E3); print(f"x {(E5 - EZ) / (EZ - E3):.5f}; srednia {m:.4f} MHz = {CM(m):.4f} cm = {MZ2E(m):.5f} ueV")
