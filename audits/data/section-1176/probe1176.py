# Audit 1176 stage A: mean J_orb - 2, mean x = L - Lcm - 1 over the probe, STOP check.  usage: probe1176.py files...
import sys, os, numpy as np
s = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'section-1112', 'ana1112.py')).read(); exec(s[s.index('def cols'):s.index('def rd')])
for f in sys.argv[1:]:
    c = cols(f); Jo = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * np.pi); x = c['L'] - c['Lcm'] - 1
    g = c['ok'] and abs(Jo.mean() - 2) <= 1e-5 and np.abs(x).max() <= 1e-4
    print(f"{os.path.basename(f)}: ok {c['ok']} t_end {c['t'][-1]:.0f} srednie J-2 {Jo.mean() - 2:+.3e} srednie x {x.mean():+.3e} max|x| {np.abs(x).max():.2e} gate {'TAK' if g else 'NIE'}")
