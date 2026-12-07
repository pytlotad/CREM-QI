# Audit 931 POST HOC (after the results, not a rule): energy relative to the reference at the run's own action, ene = D - R_ref(mu, M, C, <J_tot>, <L>)
# (as the 'energia' part of the 920 / 923 decomposition), so that the drift of J on the free orbit does not enter; baseline and switches.
import os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ana931.py')).read().split('\nR = {}')[0].replace('pr("=== H931b', 'None and pr("').replace('pr(f"  K:', 'None and pr(f"').replace('pr(f"H931b', 'None and pr(f"'))
def ene(ls):
    if ls is None: return None
    h, c, st = load(ls); n_ = len(c['t']); M = h['M1'] + h['M2']; mu = h['M1'] * h['M2'] / M; k0 = int(0.8 * n_)
    Jt = c['J_tot'][k0:].mean(); Lk = c['L'][k0:].mean(); Ek = c['EJ'][k0:].mean(); Dv = Ek + mu / (2 * Jt * Jt)
    return dict(ene=UE(Dv - Rref(mu, M, h['C'], Jt, Lk)), pos=UE(Rref(mu, M, h['C'], Jt, Lk) - Rref(mu, M, h['C'], 1.0, 0.5)), Jt=Jt, Lk=Lk)
for ch in NM:
    e = [ene(arc(p, ch)) for p in ('P', 'H2', 'H4')]
    v = [x['ene'] for x in e]; d1, d2 = v[1] - v[0], v[2] - v[1]
    print(f"  baza {ch:3s}: ene H / H2 / H4 {v[0]:+.4f} / {v[1]:+.4f} / {v[2]:+.4f} ueV | dE {d1:+.4f} / {d2:+.4f} rzad {math.log2(abs(d1) / abs(d2)):.2f} | polozenie "
          + ' / '.join(f"{x['pos']:+.3f}" for x in e) + " | L - 1/2 " + ' / '.join(f"{x['Lk'] - 0.5:+.2e}" for x in e))
for ch in ('pPs', 'oPs'):
    for a in ('NX', 'NL', 'NB', 'NC'):
        e = [ene(out(a, ch)), ene(out(a + '2', ch))]
        print(f"  {a} {ch}: ene H / H2 {e[0]['ene']:+.4f} / {e[1]['ene']:+.4f} dE {e[1]['ene'] - e[0]['ene']:+.4f} ueV")
