# Audit 1344: capture 0.95 -> 1 in a pre-loaded field.  Rules K1, H1344a, H1344r, H1344b (prereg1344.txt).  python3 -B ana1344.py -> out/ana1344.txt
# Reads out/runs/*.txt; archive L95_Ps_o of 1335 extracted to scratch u1344 for K1.  ENV (code test only): RUNS1344 = dir with run files, NOWRITE.
import os, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []; R = os.environ.get('RUNS1344', os.path.join(DD, 'out', 'runs')); U = '/tmp/claude-1000/s/069245006898/scratchpad/u1344'
def P(t): OUT.append(t); print(t, flush=True)
CH = ('H_F0', 'H_F1', 'Ps_o', 'Ps_p'); U0B = {'H_F0': 2e-7, 'H_F1': 2e-7, 'Ps_o': 4e-6, 'Ps_p': 4e-6}
def rows(fn): return [l for l in open(fn).read().splitlines() if l and l[0].isdigit()]
def load(fn):
    ls = open(fn).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]); c = {h: a[:, i] for i, h in enumerate(hd)}
    c['J'] = c['J_tot'] + c['Lcm'] * c['dtheta-2pi'] / (2 * math.pi); c['end'] = [l for l in ls if l.startswith('# END') or l.startswith('# STOP')]; return c
if not os.path.exists(os.path.join(U, 'L95_Ps_o.txt')):
    os.makedirs(U, exist_ok=True)
    with tarfile.open(os.path.join(DD, '..', 'section-1335', 'runs', 'runs1335_Ps.tar.xz')) as tf:
        ms = [m for m in tf.getmembers() if os.path.basename(m.name) == 'L95_Ps_o.txt']
        for m in ms: m.name = os.path.basename(m.name)
        tf.extractall(U, members=ms, filter='data')
k = rows(os.path.join(R, 'K_Ps_o.txt')); a = [l for l in rows(os.path.join(U, 'L95_Ps_o.txt')) if float(l.split()[1]) <= 20000]
okk = len(k) == len(a) and all(x == y for x, y in zip(k, a)); P(f'K1: {"TAK" if okk else "NIE"} ({sum(x == y for x, y in zip(k, a))} / {len(a)} wierszy t <= 2e4 identycznych z archiwum 1335 L95_Ps_o; bieg K {len(k)})')
oka = True; P('== A: orbita kolowa J = 1 z zapisem pola (t 1e4 - 5e4)')
for ch in CH:
    c = load(os.path.join(R, f'A_{ch}.txt')); m = c['t'] >= 1e4; mj = float(np.mean(c['J'][m]) - 1); xj = float(np.max(np.abs(c['J'][m] - 1))); ok = abs(mj) <= 1e-3 and xj <= 5e-3 and c['end'][0].startswith('# END'); oka &= ok
    P(f'  H1344a {ch}: {"TAK" if ok else "NIE"} (<J> - 1 {mj:+.3e}, max |J - 1| {xj:.3e}; {c["end"][0]}; cykli {int(m.sum())})')
P(f'H1344a (bramka): {"TAK" if oka else "NIE"}')
okr = True; P('== R: wodor w pustym polu przy BOXF 5 (kontrola siatki)')
for ch in CH[:2]:
    c = load(os.path.join(R, f'R_{ch}.txt')); i = np.argmax(np.abs(c['J'] - 1) < .005) if (np.abs(c['J'] - 1) < .005).any() else -1
    tu = c['t'][i] * U0B[ch] if i >= 0 else float('nan'); ok = abs(tu / 0.05183 - 1) <= .01; okr &= ok
    P(f'  H1344r {ch}: {"TAK" if ok else "NIE"} (t U0 {tu:.5f}; 1335 0,05183; prog 1 %)')
P(f'H1344r: {"TAK" if okr else "NIE"}')
okb = True; P('== L: start 0,95 w polu orbity J = 1 (LOADF)')
for ch in CH:
    c = load(os.path.join(R, f'L_{ch}.txt')); J = c['J']; cap = bool((np.abs(J - 1) < .005).any()); jx = float(J.max()); ok = (not cap) and jx <= .96; okb &= ok
    s = np.sin(c['thps']); h = len(J) // 2; sl = np.polyfit(c['t'], J, 1)[0]
    P(f'  H1344b {ch}: {"TAK" if ok else "NIE"} (wychwyt {"TAK" if cap else "brak"}; J min {J.min():.5f}, max {jx:.5f}, koniec {J[-1]:.5f}; {c["end"][0]})')
    P(f'    raport: srednie J polowy 1 / 2 {J[:h].mean():.5f} / {J[h:].mean():.5f}; nachylenie {sl:+.3e} / j.a. (= {sl / U0B[ch]:+.4f} U0); srednie sin D {s.mean():+.4f}, |sin D| {np.abs(s).mean():.4f}; zmiana znaku {np.mean(np.diff(np.sign(s)) != 0):.3f}; cps sr. {c["cps"].mean():.4f}')
P(f'H1344b (GLOWNA): {"TAK" if okb else "NIE"}')
P('kanaly: wodor F = 0 (MS1 -1/2), F = 1 (+1/2); Ps o-Ps (+1/2, +1/2), p-Ps (+1/2, -1/2) -- kazdy osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1344.txt'), 'w').write('\n'.join(OUT) + '\n')
