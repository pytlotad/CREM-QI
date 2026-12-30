# audit 1412: censored estimator of the rule-S rate (prereg1412.txt).  LC_ALL=C python3 -B ana1412.py
import math, os, re
D = os.path.dirname(os.path.abspath(__file__))
coef = float(re.search(r'G_S/E\^?2[^0-9]*([0-9.]+)', open(D + '/../section-1411/out/p1411.txt').read()).group(1))
print('wspolczynnik G_S/E^2 (p1411.txt): %.3f' % coef)
H = 6.62607015e-34; EV = 1.602176634e-19; C = 299792458.0
sets = [('E100_p1', 100, 'F = 0'), ('E100_p2', 100, 'F = 1'), ('E200_p1', 200, 'F = 0'), ('E200_p2', 200, 'F = 1')]
res = {}; ok_e = ok_q = ok_k = True
for tag, E, ch in sets:
    out = open('%s/out/runs/%s.out' % (D, tag)).read().split('RUNIDX ')[1:]
    reach = {}
    for b in out:
        i = int(b.split()[0]); reach[i] = [l.split() for l in b.splitlines() if l.startswith('CREM_REACH')]
    ends = {}
    for l in open('%s/out/runs/%s.err' % (D, tag)):
        if l.startswith('END'):
            f = l.split(); ends[int(f[2])] = dict(stop=int(f[4]), ph=int(f[6]), st=int(f[8]), tau=float(f[10]), cal=float(f[12]), oc=int(f[14]))
    G = coef * E * E; nph = 0; T = 0.0; qbad = 0; kmax = 0.0; ens = []; obs = []
    for i in range(64):
        e = ends.get(i); r = reach.get(i, [])
        if e is None: qbad += 1; continue
        if e['ph'] > 0:
            good = e['ph'] == 1 and e['st'] == 1 and len(r) == 1 and e['stop'] == 4 and r[0][11] == '1' \
                and abs(float(r[0][12]) - 2) < 1e-6 and abs(float(r[0][13]) - 0.5) < 1e-6
            if not good: qbad += 1; continue
            t = float(r[0][14]); nph += 1; T += t; ens.append(float(r[0][5])); obs.append((t, 1))
            kmax = max(kmax, abs(e['cal'] / t - 1))
        else:
            if not (e['stop'] == 0 and math.isfinite(e['cal']) and e['cal'] > 0): qbad += 1; continue
            T += e['cal']; obs.append((e['cal'], 0))
    gh = nph / T if T > 0 else float('nan'); dev = gh / G - 1; lim = 3 / math.sqrt(nph) if nph else float('inf')
    te = nph >= 30 and abs(dev) <= lim
    # Kaplan-Meier at 1/G
    S = 1.0; atrisk = len(obs)
    for t, d in sorted(obs):
        if t > 1 / G: break
        if d: S *= (1 - 1 / atrisk)
        atrisk -= 1
    w = [l for l in open('%s/out/runs/%s.time' % (D, tag))]
    print('%s (%s, %d V/cm): biegow %d, z fotonem S %d, bez fotonu %d, zlych %d; ekspozycja %.4e s' % (tag, ch, E, len(ends), nph, len(obs) - nph, qbad, T))
    print('   G_hat %.5e s^-1, G_S %.5e s^-1, G_hat/G_S - 1 = %+.4f (granica +-%.4f) -> %s; KM S(1/G_S) %.3f (exp(-1) 0,368); %s'
          % (gh, G, dev, lim, 'TAK' if te else 'NIE', S, w[0].strip() if w else ''))
    print('   H1412k max |calib/t - 1| %.3e' % kmax)
    if ens:
        Ej = sum(ens) / len(ens); f = Ej / H
        print('   foton S %.9e J = %.6f eV = %.6f MHz = %.6f nm (rozrzut %.3e eV)' % (Ej, Ej / EV, f / 1e6, C / f * 1e9, (max(ens) - min(ens)) / EV))
    res[tag] = (gh, nph)
    ok_e &= te; ok_q &= (qbad == 0); ok_k &= (kmax <= 1e-8)
oks = True
for p in ('p1', 'p2'):
    g1, n1 = res['E100_' + p]; g2, n2 = res['E200_' + p]; r = g2 / g1; s = r * math.sqrt(1 / n1 + 1 / n2)
    t = abs(r - 4) <= 3 * s; oks &= t
    print('H1412s %s: G(200)/G(100) = %.4f +- %.4f -> %s' % (p, r, s, 'TAK' if t else 'NIE'))
print('H1412e (GLOWNA): %s' % ('TAK' if ok_e else 'NIE'))
print('H1412q: %s' % ('TAK' if ok_q else 'NIE'))
print('H1412k: %s' % ('TAK' if ok_k else 'NIE'))
print('H1412s: %s' % ('TAK' if oks else 'NIE'))
