# Audit 1070 POST HOC (after out/ana1070.txt): elliptic intercepts from consecutive settled k pairs, and Delta_rule without the unsettled k 0.125.
import os, numpy as np
D = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(D, 'ana1070.py')).read(); src = src[:src.index('NEW = ')]
__file__ = os.path.join(D, 'ana1070.py'); exec(src)
ks = ('k0125', 'k025', 'k05', 'k10', 'k20')
for ch in ('F0', 'F1'):
    e = {kt: run(3, ch, kt) for kt in ks}; c = [run(5, ch, kt) for kt in ('k025', 'k05', 'k10', 'k20')]
    pr(f"{ch}: eliptyczna, wyraz wolny D - R_ref z par k: " + ' | '.join(f"{a}-{b}: {MHZ(2 * e[a]['R'] - e[b]['R']) if KV[b] == 2 * KV[a] else float('nan'):+.2f}" for a, b in zip(ks, ks[1:])) + ' MHz (k 0,125 nieustalony)')
    pc = fit(c[1:], 'Erule'); pred = PRED + cl_p(c[0]['h'], 3.0) - cl_p(e['k05']['h'], 2.0)
    for lab, x in (('para k 0,25 / 0,5', 2 * e['k025']['Erule'] - e['k05']['Erule']), ('parabola k 0,25 / 0,5 / 1', fit([e[k] for k in ('k025', 'k05', 'k10')], 'Erule', 2)),
                   ('liniowo k 0,25 / 0,5 / 1', fit([e[k] for k in ('k025', 'k05', 'k10')], 'Erule'))):
        pr(f"   Delta_rule ({lab}; kolowa liniowo k 0,5/1/2) {MHZ(pc - x):.3f} MHz / pred {(pc - x) / pred:.5f}")
    pr(f"   kolowa: wyraz wolny D - R_ref z k 0,25 / 0,5 {MHZ(2 * c[0]['R'] - c[1]['R']):+.3f} MHz, liniowo k 0,5/1/2 {MHZ(fit(c[1:], 'R')):+.3f}")
