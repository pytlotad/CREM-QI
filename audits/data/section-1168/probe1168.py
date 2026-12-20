# Audit 1168 stage A: mean J_orb - 2 and mean x = L - Lcm - L0 over the whole probe (L0 = 2 for XP, 1 for XN).  usage: probe1168.py files...
import sys, os, numpy as np
s = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'section-1112', 'ana1112.py')).read(); exec(s[s.index('def cols'):s.index('def rd')])
for f in sys.argv[1:]:
    b = os.path.basename(f); L0 = 2 if b.startswith('XP') else 1; c = cols(f); Jo = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * np.pi); x = c['L'] - c['Lcm'] - L0
    print(f"{b}: ok {c['ok']} t_end {c['t'][-1]:.0f} srednie J-2 {Jo.mean() - 2:+.3e} srednie x {x.mean():+.3e} max|x| {np.abs(x).max():.2e} gate {'TAK' if abs(Jo.mean() - 2) <= 1e-5 else 'NIE'}")
