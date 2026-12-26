# Audit 1345: delay law of capture vs length N of a coherent J = 1 field.  Rules H1345a, H1345m, H1345l (prereg1345.txt).
# python3 -B ana1345.py -> out/ana1345.txt.  Map prediction from out/map1345.txt (written before the prereg).  ENV (code test only): RUNS1345, NOWRITE.
import os, math, re, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []; R = os.environ.get('RUNS1345', os.path.join(DD, 'out', 'runs'))
def P(t): OUT.append(t); print(t, flush=True)
CH = ('H_F0', 'H_F1', 'Ps_o', 'Ps_p'); NS = (5, 10, 20); U0 = {'H': 1e-6, 'Ps': 4e-6}; E0 = {'H': 0.05184, 'Ps': 0.05191}   # empty field: 1338 (H 1e-6), 1337 / 1335 (Ps)
MAP = {}; SL = {}
for l in open(os.path.join(DD, 'out', 'map1345.txt')):
    m = re.match(r'(H|Ps) N +(\d+) tU min ([\d.]+) max ([\d.]+) mean ([\d.]+)', l)
    if m: MAP[(m.group(1), int(m.group(2)))] = (float(m.group(3)), float(m.group(4)), float(m.group(5)))
    m = re.match(r'(H|Ps) slope \(t20 - t10\) / 10: min ([\d.]+) max ([\d.]+)', l)
    if m: SL[m.group(1)] = (float(m.group(2)), float(m.group(3)))
def load(fn):
    ls = open(fn).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = {h: a[:, i] for i, h in enumerate(hd)}
    c['J'] = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); c['end'] = [l for l in ls if l.startswith('# END') or l.startswith('# STOP')]; return c
oka = True; P('== A: orbita kolowa J = 1, N obiegow, zapis pola (wszystkie cykle poza pierwszym)')
for ch in CH:
    for N in NS:
        c = load(os.path.join(R, f'A_{ch}_N{N}.txt')); j = c['J'][1:]; xj = float(np.max(np.abs(j - 1))) if len(j) else float('nan')
        ok = len(j) > 0 and xj <= 5e-3 and bool(c['end']) and c['end'][0].startswith('# END'); oka &= ok
        P(f'  H1345a {ch} N {N:2d}: {"TAK" if ok else "NIE"} (max |J - 1| {xj:.3e}; cykli {len(c["J"])}; {c["end"][0] if c["end"] else "brak END"})')
P(f'H1345a (bramka): {"TAK" if oka else "NIE"}')
okm = okl = True; TU = {}; P('== L: start 0,95 w polu N obiegow orbity J = 1 (LOADF); t U0 wychwytu (pierwsze |J - 1| < 0,005)')
for ch in CH:
    sp = ch.split('_')[0]
    for N in NS:
        c = load(os.path.join(R, f'L_{ch}_N{N}.txt')); J = c['J']; cap = np.abs(J - 1) < .005; i = int(np.argmax(cap)) if cap.any() else -1
        tu = c['t'][i] * U0[sp] if i >= 0 else float('nan'); TU[(ch, N)] = tu; lo, hi, mn = MAP[(sp, N)]; ok = lo * 0.95 <= tu <= hi * 1.05; okm &= ok
        P(f'  H1345m {ch} N {N:2d}: {"TAK" if ok else "NIE"} (t U0 {tu:.5f}; mapa {lo:.4f} - {hi:.4f}, srednia {mn:.4f}; okno x0,95 / x1,05; '
          f'/ puste pole {tu / E0[sp]:.3f}; D pierwszego cyklu {c["thps"][0]:+.3f} rad; {c["end"][0] if c["end"] else "brak END"})')
    s = (TU[(ch, 20)] - TU[(ch, 10)]) / 10; s2 = (TU[(ch, 10)] - TU[(ch, 5)]) / 5; lo, hi = SL[sp]; mono = TU[(ch, 5)] < TU[(ch, 10)] < TU[(ch, 20)]
    ok = mono and lo * 0.85 <= s <= hi * 1.15; okl &= ok
    P(f'  H1345l {ch}: {"TAK" if ok else "NIE"} ((t20 - t10) / 10 = {s:.5f}; mapa {lo:.5f} - {hi:.5f}, okno x0,85 / x1,15; rosnace {"TAK" if mono else "NIE"}; '
      f'raport (t10 - t5) / 5 = {s2:.5f}; (t20 - puste) / 20 = {(TU[(ch, 20)] - E0[sp]) / 20:.5f})')
P(f'H1345m (GLOWNA 1): {"TAK" if okm else "NIE"}'); P(f'H1345l (GLOWNA 2): {"TAK" if okl else "NIE"}')
P('raport H / Ps przy tym samym N: ' + '; '.join(f'N {N}: H F0 / o-Ps {TU[("H_F0", N)] / TU[("Ps_o", N)]:.4f}, H F1 / p-Ps {TU[("H_F1", N)] / TU[("Ps_p", N)]:.4f}' for N in NS))
P('kanaly: wodor F = 0 (MS1 -1/2), F = 1 (+1/2), U0 1e-6 Ha; Ps o-Ps (+1/2, +1/2), p-Ps (+1/2, -1/2), U0 4e-6 Ha -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1345.txt'), 'w').write('\n'.join(OUT) + '\n')
