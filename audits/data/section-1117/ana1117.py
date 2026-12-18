# Audit 1117: rules H1117h, b, c, a, w, d (prereg1117.txt).  RUNS=<out/runs> python3 -B ana1117.py [SC = time scale for dry runs]
# J = J_tot + Lcm p (1112);  Jref = mean J of cycles 2-21;  J_end = mean J over the last 10 % of cycles;  power: Wp (psi-force work per cycle) / (-Wrr);
# lag: mean sin(thps) over cycles with t > 1e4 (thps = arg of the cycle-mean unit phasor psi e^{-i phi} at the particle).
import os, math, numpy as np
RUNS = os.environ['RUNS']; SC = float(os.environ.get('SC', 1)); H = {}; pr = lambda t: print(t, flush=True); US = 1.77978e-7
def cols(path):
    ls = open(path).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()])
    c = {h: a[:, i] for i, h in enumerate(hd)}; c['ok'] = ls[-1].startswith('# END') and not any('STOP' in l for l in ls); return c
R = {}; ok = True
for tag, f in (('B080', .8), ('A125', 1.25), ('A225', 2.25)):
    for ch in ('F0', 'F1'):
        c = cols(os.path.join(RUNS, f'{tag}_{ch}.txt')); ok &= c['ok']; t = c['t'] / SC; J = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); m = len(J)
        jr = J[2:22].mean(); je = J[-max(1, m // 10):].mean(); u = t > 1e4; pw = c['Wp'][u].mean() / (-c['Wrr'][u].mean()); sd = float(np.mean(np.sin(c['thps'][u])))
        R[tag, ch] = dict(dj=je - jr, mn=float((J - jr).min()), pw=pw, sd=sd, s=1 / f)
        pr(f"{tag} {ch} (U0 = {f} U* = {f * US:.4e} Ha): J_end - Jref {je - jr:+.3e}, min {R[tag, ch]['mn']:+.3e}; moc prowadzenia / promieniowania (t > 1e4) {pw:.3f}; <sin thps> {sd:+.3f} (U*/U0 {1 / f:.3f}); cykli {m}")
C = ('F0', 'F1')
H['h'] = ok; H['b'] = all(R['B080', c]['dj'] < -5e-3 for c in C); H['c'] = all(R['A125', c]['dj'] < -5e-3 for c in C)
H['a'] = all(R['A225', c]['dj'] > -3e-3 and R['A225', c]['mn'] > -3e-3 for c in C)
H['w'] = all(.85 <= R['A225', c]['pw'] <= 1.15 for c in C); H['d'] = all(abs(abs(R['A225', c]['sd']) - R['A225', c]['s']) <= .1 for c in C)
for q in 'hbcawd': pr(f"H1117{q}: {'TAK' if H[q] else 'NIE'}")
