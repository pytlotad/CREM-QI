#!/usr/bin/env python3
# Audit 1061 POST HOC (after results): the telescoping check of H1061z with dUtot taken from U after the last write before TDRAG
# (Ulast of interval 0), i.e. including the scripted jump; the probe's Ufirst of interval 1 is taken after the jump.
import os
D = os.path.dirname(os.path.abspath(__file__))
for c in ['H_F0', 'H_F1', 'P_pPs', 'P_oPs']:
    S = {}
    for l in open(os.path.join(D, 'out/runs/A4_%s.txt' % c)):
        if l.startswith('# 1061 SUM'):
            w = l.split(); S[int(w[3])] = dict(zip(w[4::2], map(float, w[5::2])))
    s = S[1]; d = s['Ulast'] - S[0]['Ulast']
    print('%-6s dUtot(from U before the jump) %.6e  minus (dM+dW+dJ) %.3e | probe dUtot minus (dM+dW) %.3e' % (c, d, d - (s['dM'] + s['dW'] + s['dJ']), s['dUtot'] - (s['dM'] + s['dW'])))
