# Audit 1260 POST HOC: circular distance of the capture phase from periapsis; theta0 = -ln U vs Exp(1).  Reads out/capture1260.txt.
import os, numpy as np
from scipy import stats
H0 = os.path.dirname(os.path.abspath(__file__)); U = []
for l in open(os.path.join(H0, 'out', 'capture1260.txt')):
    p = l.split(); d = {p[i]: p[i + 1] for i in range(1, len(p) - 1, 2)}; U.append(float(d['U']))
U = np.array(U); o = U > .5; cd = np.minimum(U, 1 - U); th = -np.log(np.where(U > 0, U, 1.0))
out = [f'U > 0,5: {int(o.sum())}, wszystkie 1 - U = {float((1 - U[o]).max()):.1e} (M = 2 pi z dokladnoscia double: perycentrum od strony wchodzacej)',
       f'odleglosc kolowa od perycentrum min(U, 1 - U): decyle 10/50/90 % ' + ' / '.join(f'{x:.4f}' for x in np.percentile(cd, [10, 50, 90])) + f', max {cd.max():.4f}',
       f'theta0 = -ln U wobec Exp(1): KS p {stats.kstest(th, "expon").pvalue:.2g}; ulamek theta0 < 0,1: {(th < .1).mean():.3f} (Exp: 0,095)']
print('\n'.join(out)); open(os.path.join(H0, 'out', 'post1260.txt'), 'w').write('\n'.join(out) + '\n')
