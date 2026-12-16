# Audit 1096 POST HOC (after the runs): growth of the centre-of-mass motion since the start (cycles 2 - 21) removed from the level reading:
# dE = change of the cycle mean of P^2 / (2 MT) (EJa - EJi), dJ = change of dJc.  The starting value belongs to the relative motion (P = p1 + p2 without the field part).
import io, contextlib, sys, os
P = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'ana1096.py')
s = open(P).read().replace('os.path.abspath(__file__)', repr(os.path.abspath(P)))
with contextlib.redirect_stdout(io.StringIO()): exec(s)
def raw(nm):
    ls = open(os.path.join(R_, nm + '.txt')).read().splitlines(); hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]
    return {k: np.array(v) for k, v in zip(hd, zip(*[[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()]))}
def fix(r, lo=.8, hi=1.):
    c = raw(r['name']); m = len(c['t']); i = slice(int(lo * m), int(hi * m)); b = slice(2, 22); ph = r['Er'] - r['D']; J, E = c['J_tot'][i], c['EJs'][i]
    ec = c['EJa'] - c['EJi']; dE = ec[i].mean() - ec[b].mean(); dJ = c['dJc'][i].mean() - c['dJc'][b].mean(); D0 = (E + mu_ / (2 * J * J)).mean() + ph
    Li = 1 if '_A_' in r['name'] else 2; L = c['L'][i].mean(); Lc = c['Lcm'][i].mean() - c['Lcm'][b].mean()   # level at the same (J, L): fine-structure term mu / (2 n^3 C^2) x (-1 / L) ...
    fs = lambda J_, L_: -mu_ / (2 * 137. ** 2) * (1 / (J_ ** 3 * L_) - 3 / (4 * J_ ** 4)) ; jm = J.mean()
    q0 = D0 - fs(jm, L); q1 = D0 - dE + mu_ / 8 * dJ - fs(jm - dJ, L - Lc)
    return D0, D0 - dE + mu_ / 8 * dJ, MHZ(dE), dJ, (c['Py'][i].mean(), c['Px'][i].mean()), q0, q1, (c['Py'][b].mean(), c['Px'][b].mean())
pr('=== odczyt w oknach czasu [MHz], poziom minus struktura subtelna przy (J, L) okna, wzgledem okna 10-20 %: surowy / bez przyrostu srodka masy ===')
for key, r in sorted(RR.items()):
    b = fix(r, .1, .2); w = [fix(r, x, x + .1) for x in (.1, .3, .5, .7, .9)]; z = fix(r)
    pr('  ' + ' '.join(key) + ': ' + ' '.join(f'{MHZ(a[5] - b[5]):+.3f}/{MHZ(a[6] - b[6]):+.3f}' for a in w) + f' | koniec: dE_cm {z[2]:.3f} MHz, dJ {z[3]:.2e} (w D {-MHZ(mu_ / 8 * z[3]):+.3f} MHz), Py {z[7][0]:+.2e} -> {z[4][0]:+.2e}')
pr('=== odchylka rozszczepienia po odjeciu ruchu srodka masy [MHz] (bieg / prognoza) ==='); W = {}
for ch in ('F0', 'F1'):
    for g, gv in (('G5', '0.0005'), ('G10', '0.001')):
        v = {}
        for k in ('k05', 'k10'):
            x, y = RR[(g, 'D', ch, k if g == 'G5' else 'k05')], RR[(g, 'A', ch, k)]; pd = MHZ(PRED + cl_p(x['h'], 2.) - cl_p(y['h'], 1.)); v[k] = MHZ(fix(x)[1] - fix(y)[1]) - pd
        v['k0'] = 2 * v['k05'] - v['k10']; W[(g, ch)] = v['k0']
        for k, kk in (('k05', '0.5'), ('k10', '1.0'), ('k0', 'k0')):
            p = PJ[f'2_{gv}_{kk}']; p = p if k == 'k0' else p['tot']; pr(f'  {ch} {g} {k}: {v[k]:+.3f} / {p:+.3f} | roznica {v[k] - p:+.3f}')
for ch in ('F0', 'F1'): pr(f"  {ch}: GAM -> 0 liniowo {2 * W[('G5', ch)] - W[('G10', ch)]:+.3f} (prognoza {pg:+.3f})")
for nm, d in (('GAM 5e-4, k -> 0', [W[('G5', c)] for c in ('F0', 'F1')]), ('GAM -> 0, k -> 0', [2 * W[('G5', c)] - W[('G10', c)] for c in ('F0', 'F1')])):
    e = [DA + z + MHZ(cl_p(RR[('G5', 'D', c, 'k05')]['h'], 2.) - cl_p(RR[('G5', 'A', c, 'k05')]['h'], 1.)) for c, z in zip(('F0', 'F1'), d)]; m = np.mean(e)
    for t, q in zip((e[0], e[1], m), ('F0', 'F1', 'srednia')): pr(f"  {nm} {q}: {t:.3f} MHz = {CM(t):.5f} cm = {MZ2E(t):.5f} ueV" + (f" | od pomiaru {t - 10969.045:+.3f} MHz" if q == 'srednia' else ''))
