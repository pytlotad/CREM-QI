# Audit 1347: grid test of the residual g / (J cps) - 1 (1346).  local1325 unchanged; WAUTO 1 replaced by explicit W (value printed by WAUTO in the
# reference runs, %.17g round-trips) and DX.  Reference DX = W/5: hydrogen L95_H_F{0,1}_u10 of 1338 (U0 1e-6, TEND 8e4), Ps L95_Ps_{o,p} of 1335.
# K_H_F0: W, DX = W/5 explicit, TEND 2e4 -- rows must equal the 1338 archive.  G10 (DX = W/10): H F0, F1 (TEND 8e4), Ps o, p (TEND 2e4);
# G75 (DX = W/7.5): H F0, F1 (TEND 8e4).  Longest first.
import sys, subprocess, os
src = subprocess.run([sys.executable, '-B', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'section-1335', 'runs', 'jobs1335.py')], capture_output=True, text=True, check=True).stdout
L = {l.split()[0][4:]: ' '.join(l.split()[1:]) for l in src.splitlines() if l.startswith('L95_')}
WV = {'H': 0.50027230851074378, 'Ps': 1.0}
def mk(ch, div, te):
    sp = ch.split('_')[0]; l = L[ch]; assert l.count(' WAUTO=1 ') == 1 and l.count(' TEND=300000') == 1 and l.endswith('TEND=300000')
    if sp == 'H': a = ' KAPPA=-2e-07 KAPR=-2e-07 '; assert l.count(a) == 1; l = l.replace(a, ' KAPPA=-1e-06 KAPR=-1e-06 ')
    W = WV[sp]; return l.replace(' WAUTO=1 ', f' W={W!r} DX={W / div!r} ').replace('TEND=300000', f'TEND={te}')
J = [('G10_H_F0', mk('H_F0', 10, 80000)), ('G10_H_F1', mk('H_F1', 10, 80000)), ('G75_H_F0', mk('H_F0', 7.5, 80000)), ('G75_H_F1', mk('H_F1', 7.5, 80000)),
     ('G10_Ps_o', mk('Ps_o', 10, 20000)), ('G10_Ps_p', mk('Ps_p', 10, 20000)), ('K_H_F0', mk('H_F0', 5, 20000))]
for n, l in J: print(n, l)
