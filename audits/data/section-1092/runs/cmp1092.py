# Audit 1092: local1092 (fast deposit) against the partial local1085 runs, cycle by cycle.  python3 cmp1092.py <fast.txt> <orig.txt>
import sys, numpy as np
def ld(p):
    T = open(p).read().splitlines()[:-1]; c = [l for l in T if l.startswith('# k t ')][0][2:].split(); R = [l.split() for l in T if l and l[0] != '#']
    return c, np.array([r for r in R if len(r) == len(c)], float)
c, a = ld(sys.argv[1]); _, b = ld(sys.argv[2]); m = min(len(a), len(b)); d = abs(a[:m] - b[:m]).max(0)
print(sys.argv[1].split('/')[-1], 'cykli', m, 'max |roznica|:', ' '.join(f'{k} {x:.0e}' for k, x in zip(c, d) if k in ('t', 'J_tot', 'L', 'dtheta-2pi', 'EJs', 'Jr', 'Nps', 'Nch')))
