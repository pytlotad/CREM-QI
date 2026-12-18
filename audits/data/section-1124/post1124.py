# Audit 1124 POST HOC (after the verdicts): torque balance and radial-clock increment dpr (per cycle / 2 pi) in windows, runs S1, S1K, S2, N.
import os, numpy as np
p = '/home/teddy/Projekty/CREM-QI/audits/data/section-1112/ana1112.py'; s = open(p).read(); __file__ = p; os.environ.setdefault('A11', ''); exec(s[s.index('import os'):s.index('# (1) shift runs')])
for nm in ('S1_F0', 'S1K_F0', 'S2_F0', 'S2_F1', 'N_F0'):
    c = cols(f'/home/teddy/Projekty/CREM-QI/audits/data/section-1124/out/runs/{nm}.txt'); T = np.diff(c['t']).mean(); out = []
    for a in (0, 1e3, 1e4, 3e4, 4e4):
        u = (c['t'] >= a) & (c['t'] < a + (1e3 if a < 1e4 else 1e4))
        out.append(f"t{a:.0e}: L {np.mean(c['L'][u] - c['Lcm'][u]):.4f} sps {np.mean(np.sin(c['thps'][u])):+.2f} sch {np.mean(np.sin(c['thch'][u])):+.2f} Np {c['Np'][u].mean() / T:+.2e} Nch {c['Nch'][u].mean() / T:+.2e} NL {c['NL'][u].mean() / T:+.2e} dpr {c['dpr'][u].mean():+.2e}")
    print(nm); [print('  ' + o) for o in out]
