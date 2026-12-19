# Audit 1158: rules H1158h, l, s (prereg1158.txt); A U0 1e-7, B U0 1e-6; reference 1157 (U0 2e-7).  RUNS=<out/runs> python3 -B ana1157.py.  Reading as ana1114 (1112: J_orb = J_tot + Lcm p; D as 1097 / 1111).
import os, math, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); RUNS = os.environ.get('RUNS', os.path.join(D, 'out', 'runs'))
p = os.path.join(D, '..', 'section-1112', 'ana1112.py'); s = open(p).read(); __file__ = p; exec(s[s.index('import os'):s.index('# (1) shift runs')])
RUNS = os.environ.get('RUNS', os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(p))), 'section-1158', 'out', 'runs')); H = {}; pr = lambda t: print(t, flush=True)
W7 = [(3e5 + 1e5 * i, 4e5 + 1e5 * i) for i in range(7)]; LW = (3e5, 1e6); MHZ = 4.135667696e-3; REF = {'F0': 0.0158, 'F1': 0.0224}; okh = True; okl = True; oks = True
for g, U in (('A', '1e-7'), ('B', '1e-6')):
  S = {}; pr(f'== {g}: U0 {U} Ha')
  for c in ('F0', 'F1'):
      R = {'P': rd(os.path.join(RUNS, g + 'P_' + c + '.txt'), 2., 1), 'N': rd(os.path.join(RUNS, g + 'N_' + c + '.txt'), 1., 1)}
      xs = {k: av(R[k], 'x', *LW) for k in 'PN'}; h = R['P']['ok'] and R['N']['ok'] and all(abs(v) <= 1e-4 for v in xs.values()); okh &= h
      ln = lambda w: av(R['P'], 'D', *w) - av(R['N'], 'D', *w) - DIR[2] - R['P']['pr'] + R['N']['pr']
      L = ln(LW); win = [ln(w) for w in W7]; sd = float(np.std(win, ddof=1)); okl &= abs(L - REF[c]) <= 0.02; oks &= sd <= 0.03
      t = DIR[2] + AE(2, 2., .5) - AE(2, 1., -.5) + R['P']['pr'] - R['N']['pr'] + L; S[c] = t
      pr(f"{c}: ok P {R['P']['ok']} N {R['N']['ok']}; srednie x P {xs['P']:+.2e} N {xs['N']:+.2e}; poziom N okna " + ' '.join(f"{av(R['N'], 'D', *w):+.4f}" for w in W7))
      pr(f"{c}: linia PN okna 100 tys.: " + ' '.join(f'{v:+.4f}' for v in win) + f"; std {sd:.4f}")
      pr(f"{c}: reszta PN (300 tys. - 1e6) {L:+.4f} MHz = {L * MHZ:+.2e} ueV; U0 2e-7 (1157): {REF[c]:+.4f}; roznica {L - REF[c]:+.4f} MHz = {(L - REF[c]) * MHZ:+.2e} ueV")
      pr(f"{c}: linia {t:.4f} MHz = {29979.2458 / t:.5f} cm = {t * EV:.5f} ueV")
  tm = (S['F0'] + S['F1']) / 2; pr(f"srednia F: {tm:.4f} MHz = {29979.2458 / tm:.5f} cm = {tm * EV:.5f} ueV; od pomiaru 10 969,045(15): {tm - 10969.045:+.4f} MHz = {(tm - 10969.045) * MHZ:+.2e} ueV")
for q, v in (('h', okh), ('l', okl), ('s', oks)): pr(f"H1158{q}: {'TAK' if v else 'NIE'}")
