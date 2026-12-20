# Audit 1165: start probes -- mean J_orb - 2 and mean x = L - Lcm - 1 over the whole probe (t 0 - TEND).  usage: probe1165.py files...
import sys, os, numpy as np
s = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'section-1112', 'ana1112.py')).read(); exec(s[s.index('def cols'):s.index('def rd')])
for f in sys.argv[1:]:
    c = cols(f); Jo = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * np.pi); x = c['L'] - c['Lcm'] - 1
    n0 = [l for l in open(f) if l.startswith('# 871')][0].split(' N0 ')[1].split()[0]
    print(f"{os.path.basename(f)}: ok {c['ok']} t_end {c['t'][-1]:.0f} N0(druk) {n0} srednie J-2 {Jo.mean() - 2:+.3e} srednie x {x.mean():+.3e} max|x| {np.abs(x).max():.2e}")
