# audit 1413: censored estimator with / without CREM_SKIP_TO_PHOTON_UNCAPPED (prereg1413.txt).  LC_ALL=C python3 -B ana1413.py
import math, os, re
D = os.path.dirname(os.path.abspath(__file__))
coef = float(re.search(r'G_S/E\^?2[^0-9]*([0-9.]+)', open(D + '/../section-1411/out/p1411.txt').read()).group(1))
G2P = 6.266714e8
H = 6.62607015e-34; EV = 1.602176634e-19; C = 299792458.0
print('G_S/E^2 (p1411.txt) %.3f; G_2p silnika %.6e s^-1' % (coef, G2P))
def load(tag, stark, Lb):
    out = open('%s/out/runs/%s.out' % (D, tag)).read().split('RUNIDX ')[1:]
    reach = {}
    for b in out:
        reach[int(b.split()[0])] = [l.split() for l in b.splitlines() if l.startswith('CREM_REACH')]
    ends = {}
    for l in open('%s/out/runs/%s.err' % (D, tag)):
        if l.startswith('END'):
            f = l.split(); ends[int(f[2])] = dict(stop=int(f[4]), ph=int(f[6]), st=int(f[8]), cal=float(f[12]))
    nph = 0; T = 0.0; bad = 0; ens = []
    for i in range(64):
        e = ends.get(i); r = reach.get(i, [])
        if e is None: bad += 1; continue
        if e['ph'] > 0:
            ok = e['ph'] == 1 and e['st'] == stark and len(r) == 1 and e['stop'] in (3, 4) and r[0][11] == '1' \
                and abs(float(r[0][12]) - 2) < 1e-6 and abs(float(r[0][13]) - Lb) < 1e-6
            if not ok: bad += 1; continue
            nph += 1; T += float(r[0][14]); ens.append(float(r[0][5]))
        else:
            if not (e['stop'] == 0 and math.isfinite(e['cal']) and e['cal'] > 0): bad += 1; continue
            T += e['cal']
    wall = float(open('%s/out/runs/%s.time' % (D, tag)).read().split()[1])
    return nph, T, bad, ens, wall
def line(ens):
    if not ens: return ''
    Ej = sum(ens) / len(ens); f = Ej / H
    return 'foton %.6f eV = %.6f MHz = %.6f nm (rozrzut %.2e eV)' % (Ej / EV, f / 1e6, C / f * 1e9, (max(ens) - min(ens)) / EV)
ok_e = True; walls = []
for tag, E, ch in [('E50_p1', 50, 'F = 0'), ('E50_p2', 50, 'F = 1'), ('E100_p1', 100, 'F = 0'), ('E100_p2', 100, 'F = 1')]:
    nph, T, bad, ens, wall = load(tag, 1, 0.5); G = coef * E * E; gh = nph / T; d = gh / G - 1; lim = 3 / math.sqrt(max(nph, 1))
    t = nph >= 30 and abs(d) <= lim and bad == 0; ok_e &= t
    if E == 100: walls.append(wall / 64)
    print('%s (%s, %d V/cm, przelacznik): fotony S %d / 64, zlych %d; G_hat %.5e, G_S %.5e, G_hat/G_S - 1 = %+.4f (granica %.4f) -> %s; sciana %.1f s (%.1f s / bieg)'
          % (tag, ch, E, nph, bad, gh, G, d, lim, 'TAK' if t else 'NIE', wall, wall / 64))
    print('   ' + line(ens))
ok_w = all(w <= 60 for w in walls)
ok_p = True
for p, ch in [('p1', 'F = 0'), ('p2', 'F = 1')]:
    r = {}
    for s in ('on', 'off'):
        nph, T, bad, ens, wall = load('P2%s_%s' % (s, p), 0, 1.5); r[s] = (nph / T if T > 0 else float('nan'), nph, bad)
        print('P2%s_%s (%s, 2P, E 0): fotony %d / 64, zlych %d; G_hat %.5e, G_hat/G_2p - 1 = %+.4f (raport); sciana %.1f s (%.1f s / bieg)'
              % (s, p, ch, nph, bad, r[s][0], r[s][0] / G2P - 1, wall, wall / 64))
        print('   ' + line(ens))
    rat = r['on'][0] / r['off'][0]; n = min(r['on'][1], r['off'][1]); lim = 3 * math.sqrt(2 / max(n, 1))
    t = abs(rat - 1) <= lim and r['on'][2] == 0 and r['off'][2] == 0; ok_p &= t
    print('H1413p %s: G_on / G_off = %.4f (granica +-%.4f) -> %s' % (ch, rat, lim, 'TAK' if t else 'NIE'))
print('H1413e (GLOWNA): %s' % ('TAK' if ok_e else 'NIE'))
print('H1413w: %s (srednia sciana na bieg 100 V/cm: %s s)' % ('TAK' if ok_w else 'NIE', ' / '.join('%.1f' % w for w in walls)))
print('H1413p: %s' % ('TAK' if ok_p else 'NIE'))
