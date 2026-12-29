# Audit 1411: analysis of the main runs (out/runs2) against the probe (out/p1411.txt).  Prereg hypotheses H1411d, H1411z; report photon line.
import re, math, os
D = os.path.dirname(os.path.abspath(__file__)); O = os.path.join(D, 'out'); RD = os.path.join(O, 'runs2')
H = 6.62607015e-34; C = 299792458.0; EV = 1.602176634e-19
coef = None
for l in open(os.path.join(O, 'p1411.txt')):
    m = re.search(r'G_S/E\^2 ([0-9.]+) s', l)
    if m: coef = float(m.group(1))
def read(tag):
    runs = {}
    for l in open(os.path.join(RD, tag + '.err')):
        m = re.match(r'END idx (\d+) stop (\d+) photons (\d+) stark (\d+) tau (\S+)', l)
        if m: runs[int(m.group(1))] = dict(stop=int(m.group(2)), ph=int(m.group(3)), st=int(m.group(4)), tau=float(m.group(5)), reach=[])
    cur = None
    for l in open(os.path.join(RD, tag + '.out')):
        if l.startswith('RUNIDX'): cur = int(l.split()[1]); continue
        if l.startswith('CREM_REACH') and cur in runs:
            f = l.split()[1:]
            runs[cur]['reach'].append(dict(E=float(f[4]), k=int(f[10]), n=float(f[11]), L=float(f[12]), t=float(f[13])))
    return runs
out = ['wspolczynnik G_S/E^2 z sondy: %.3f s^-1 (V/cm)^-2' % coef]
verd = {}
for tag in ('Z_p1', 'Z_p2'):
    r = read(tag)
    ok = all(v['ph'] == 0 and v['stop'] == 4 for v in r.values()) and len(r) == 4
    out.append('%s (E = 0): %d biegow, stop %s, fotony %s -> %s' % (tag, len(r), sorted(set(v['stop'] for v in r.values())),
               sorted(set(v['ph'] for v in r.values())), 'OK' if ok else 'NIE'))
    verd[tag] = ok
for E in (50, 100):
    for p in (1, 2):
        tag = 'S%d_p%d' % (E, p); r = read(tag); G = coef * E * E
        done = {i: v for i, v in r.items() if v['stop'] != 0}
        cens = len(r) - len(done)
        good = all(v['ph'] == 1 and v['st'] == 1 and v['stop'] in (3, 4) and len(v['reach']) == 1 for v in done.values())
        ts = [v['reach'][0]['t'] for v in done.values() if v['reach']]
        tm = sum(ts) / len(ts) if ts else float('nan'); N = len(ts)
        dev = tm * G - 1; lim = 3 / math.sqrt(N) if N else 0
        Es = [v['reach'][0]['E'] for v in done.values() if v['reach']]
        Em = sum(Es) / len(Es) if Es else float('nan')
        nb = [v['reach'][0]['n'] for v in done.values() if v['reach']]; Lb = [v['reach'][0]['L'] for v in done.values() if v['reach']]
        kk = sorted(set(v['reach'][0]['k'] for v in done.values() if v['reach']))
        f = Em / H
        ok = good and cens <= 0.05 * len(r) and abs(dev) <= lim
        verd[tag] = ok
        out.append('%s (F = %d): biegow %d, ukonczonych %d, cenzurowanych %d; 1 foton S i stan koncowy n = 1 w kazdym: %s; harmoniczne %s'
                   % (tag, p - 1, len(r), len(done), cens, good, kk))
        out.append('   sredni czas fotonu %.4e s (1/G_S %.4e s); t G_S - 1 = %+.4f (granica +-%.4f) -> %s; n przed %.6f-%.6f, L przed %.6f-%.6f'
                   % (tm, 1 / G, dev, lim, 'OK' if ok else 'NIE', min(nb), max(nb), min(Lb), max(Lb)))
        out.append('   energia fotonu S srednio %.9e J = %.6f eV, %.6f MHz, %.6f nm (rozrzut %.3e eV)'
                   % (Em, Em / EV, f / 1e6, C / f * 1e9, (max(Es) - min(Es)) / EV))
out.append('H1411d (GLOWNA): %s' % ('TAK' if all(verd[t] for t in verd if t.startswith('S')) else 'NIE'))
out.append('H1411z: %s' % ('TAK' if verd['Z_p1'] and verd['Z_p2'] else 'NIE'))
print('\n'.join(out))
