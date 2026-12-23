# Audit 1279: verdicts V, K1279a / b / e, H1279a (main), H1279h, H1279c (prereg1279.txt) -> out/ana1279.txt.  Each channel separately.
# p2 = (Eq - E1N) / (E2N - E1N) from '# 1279 S' lines (clamped to [0, 1] for the means, as the RR 6 drag); Gamma = FACC A_dyn from '# 971 ADYN'; t from the ADYN instant.
import os, glob, math, tarfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out', 'runs'); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
def load(p):
    r = dict(S=[], half=None, end=False, stop=False, A=None, w=None, t0=None, fac=None)
    for ln in open(p):
        if ln.startswith('# 971 ADYN'): z = ln.split(); r['t0'] = float(z[4]); r['A'] = float(z[6]); r['w'] = float(z[8]); r['fac'] = float(z[z.index('FACC') + 1]); r['adyn'] = ln
        elif ln.startswith('# 1279 S'): z = ln.split(); r['S'].append((float(z[3]), float(z[4])))
        elif ln.startswith('# 971 HALF'): r['half'] = float(ln.split()[4])
        elif ln.startswith('# END'): r['end'] = True
        elif ln.startswith('# STOP'): r['stop'] = True
    r['S'] = np.array(r['S']); return r
CH = ['F0', 'F1', 'pPs', 'oPs']; NM = {'F0': 'wodor F = 0', 'F1': 'wodor F = 1', 'pPs': 'p-Ps', 'oPs': 'o-Ps'}
R980 = {}
with tarfile.open(os.path.join(D, '..', 'section-980', 'runs', 'runs980.tar.xz')) as tf:
    for m in tf.getmembers():
        if m.name.endswith('.txt'):
            for ln in tf.extractfile(m).read().decode().split('\n'):
                if ln.startswith('# 971 ADYN'):
                    for ch in CH:
                        if f'_{ch}_' in m.name: z = ln.split(); R980[ch] = (float(z[6]), float(z[8]))
allok = True; vk_a = vk_b = True; H = {'a': [], 'h': [], 'c': []}
for ch in CH:
    fs = sorted(glob.glob(os.path.join(O, f'Z_{ch}_*.txt'))); Z = [load(f) for f in fs]; K = load(os.path.join(O, f'K_{ch}.txt'))
    ok = len(Z) == 24 and all(z['end'] and not z['stop'] for z in Z) and K['end'] and not K['stop']; allok &= ok
    G = K['fac'] * K['A']; tau = 1 / G; w = K['w']
    P(f'=== {NM[ch]}: biegi {len(Z)} (END bez STOP: {sum(z["end"] and not z["stop"] for z in Z)}), STOP {sum(z["stop"] for z in Z)}; w {w:.6f} Ha = {w * 27.211386245988:.4f} eV = {45.56335253 / w:.3f} nm = {w * 6.579683920502e9:.4e} MHz; Gamma {G:.5e} /j.a., tau {tau:.1f} j.a.')
    a980, w980 = R980[ch]; same = all(abs(z['A'] / a980 - 1) < 1e-6 and abs(z['w'] / w980 - 1) < 1e-9 for z in Z + [K]); vk_b &= same
    P(f'  K1279b ADYN = 980 (A {a980:.10e}, w {w980:.12e}) we wszystkich biegach: {"T" if same else "N"}')
    kp = K['S'][:, 1]; ka = K['half'] is None and kp.min() >= 0.99; vk_a &= ka
    P(f'  K1279a kontrola bez szumu, DELTA 0: HALF {"brak" if K["half"] is None else K["half"]}, min p2 {kp.min():.6f}, max p2 {kp.max():.6f} -> {"T" if ka else "N"}')
    tg = np.arange(0, 10 * tau + 1e-9, 5.0); PM = []; above = []; pend = []; th = []
    for z in Z:
        s = z['S']; x = s[:, 0] - z['t0']; PM.append(np.interp(tg, x, np.clip(s[:, 1], 0, 1))); above.append(s[:, 1].max()); pend.append(s[-1, 1])
        th.append((z['half'] - z['t0']) / tau if z['half'] is not None else np.nan)
    PM = np.array(PM); mp = PM.mean(0); th = np.array(th); above = np.array(above); pend = np.array(pend)
    u = tg <= 0.5 * tau; sl = np.polyfit(tg[u], mp[u], 1)[0] / G; v = tg <= 4 * tau; dev = np.abs(mp[v] - np.exp(-G * tg[v])).max()
    ha = dev < 0.04 and -1.1 <= sl <= -0.9; H['a'].append(ha)
    dn = ~np.isnan(th); fr = dn.mean(); med = float(np.median(th[dn])) if dn.any() else float('nan')
    hh = -0.1 <= sl <= 0 and 0.25 <= fr <= 0.75 and 2 <= med <= 5; H['h'].append(hh)
    cv = th[dn].std() / th[dn].mean() if dn.sum() > 1 else float('nan'); hc = 0.8 <= cv <= 1.2; H['c'].append(hc)
    P(f'  <p2> ' + ', '.join(f'{g} tau {mp[int(round(g * tau / 5))]:.3f}' for g in (0.25, 0.5, 1, 2, 4, 10) if int(round(g * tau / 5)) < len(mp)))
    P(f'  H1279a: nachylenie <p2> na [0; 0,5 tau] = {sl:+.4f} Gamma (wymog -1,1..-0,9), max |<p2> - e^(-Gamma t)| na [0; 4 tau] = {dev:.3f} (wymog < 0,04) -> {"T" if ha else "N"}')
    P(f'  H1279h: nachylenie {sl:+.4f} Gamma (wymog -0,1..0), zejscie do 10 tau {dn.sum()}/24 = {fr:.3f} (0,25..0,75), mediana t_half {med:.2f} tau (2..5) -> {"T" if hh else "N"}')
    P(f'  H1279c: CV t_half {cv:.3f} (wykladniczy: 0,8..1,2) -> {"T" if hc else "N"}; t_half / tau: ' + ' '.join(f'{x:.2f}' for x in np.sort(th[dn])))
    P(f'  RAPORT: kiedykolwiek p2 > 1: {(above > 1).mean():.3f}; max p2 {above.max():.4f}; na koncu p2 > 1: {(pend > 1).sum()}/24, w [0,5; 1]: {((pend > 0.5) & (pend <= 1)).sum()}/24; '
      f'min t_half {np.nanmin(th) if dn.any() else float("nan"):.2f} tau; 980 (DELTA 1e-3, bez szumu) t_half {"1590,3" if ch[0] == "F" else "3177,0"} j.a. = {(1590.3 if ch[0] == "F" else 3177.0) / tau:.2f} tau')
P(f'V (96 biegow + 4 kontrole END bez STOP): {"TAK" if allok else "NIE"}')
P(f'K1279a (kontrola bez szumu nie startuje, 4/4): {"TAK" if vk_a else "NIE"}; K1279b (ADYN = 980): {"TAK" if vk_b else "NIE"}')
e1, e2 = (open(os.path.join(O, f)).read() for f in ('E979_F0.txt', 'E1279_F0.txt')); P(f'K1279e (local1279 bez przelacznikow = local979 bajt w bajt, TEND 1300): {"TAK" if e1 == e2 else "NIE"}')
for k, nm in (('a', 'H1279a (GLOWNA; wykladnik od t = 0 z tempem A)'), ('h', 'H1279h (model zabawkowy)'), ('c', 'H1279c (wykladnicze chwile)')):
    P(f'{nm}: ' + ', '.join(f'{NM[c]} {"T" if x else "N"}' for c, x in zip(CH, H[k])) + f' -> {"TAK" if all(H[k]) else "NIE"}')
open(os.path.join(D, 'out', 'ana1279.txt'), 'w').write('\n'.join(OUT) + '\n')
