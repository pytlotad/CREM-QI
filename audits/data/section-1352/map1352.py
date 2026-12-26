# Audit 1352 (theory, before prereg): factor R = U0 t / ln(J_cap / J0) of the 1342 trace-sum map (runmap of ../section-1345/map1345.py, empty field)
# for starts J0 = 0.80 ... 0.99; Ps (mu 0.5) and hydrogen, U0 4e-6 / 1e-6.  Also records the pass index and mean sin D along the capture.
import math, sys, numpy as np
sys.path.insert(0, '../section-1345'); from map1345 import runmap
MU = {'H': 1 / (1 + 1 / 1836.15267343), 'Ps': 0.5}; U = {'H': 1e-6, 'Ps': 4e-6}
if __name__ == '__main__':
    L = []
    for sp in ('Ps', 'H'):
        for J0 in (0.80, 0.85, 0.88, 0.90, 0.92, 0.94, 0.95, 0.96, 0.97, 0.98, 0.985):
            tu, Jc, _, _ = runmap(MU[sp], U[sp], 0, 0.0, J0=J0, tmax_u=1.0)
            L.append(f'{sp} J0 {J0:.3f}: t U0 {tu:.5f}, J_cap {Jc:.5f}, granica {math.log(Jc / J0):.5f}, R {tu / math.log(Jc / J0):.4f}'); print(L[-1], flush=True)
    open('out/map1352.txt', 'w').write('\n'.join(L) + '\n')
