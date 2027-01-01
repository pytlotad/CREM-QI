# Audit 1425: dose HFCS 10 on the 1424 hydrogen 1S circle (same HB line, MS, TEND); K24 byte control vs archive runs1424.
import os
D = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(D, '../../section-1424/runs/jobs1424.py')).read().split('for v, sw')[0]
ns = {}; exec(src, ns); HB, MS = ns['HB'], ns['MS']
for f in ('F0', 'F1'): print(f'H10_{f} local1424 {HB} {MS[f]} SPSH=1 HFCS=10 TEND=300000')
for f in ('F0', 'F1'): print(f'K24_{f} local1424 {HB} {MS[f]} TEND=2000')
