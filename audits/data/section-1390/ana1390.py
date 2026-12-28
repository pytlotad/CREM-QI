# Audit 1390: the power rule (1254, 1255) offline.  T1: identity (m1^2 + m2^2)/M^2 = 1 - 2 mu/M (self-reaction share of the pair dipole power,
# |q1| = |q2| = e, opposite charges: q_d = e).  T2 (main): every run that holds in a loss mode (1117 H F = 0 / F = 1, 1186 / 1187 Ps M1, 1188 Ps F,
# 1254 M1 3:1) gives the threshold from the steady lag, X = <sin thps> U0 (t > 1e4, as ana1117 / 1186 / 1187 / 1188 / 1254), f_meas = X / U*;
# compared with f of the mode (M1: 1 - 2 mu/M, F: 1).  Error: std of 10 time blocks / sqrt(10).  T3: report of the power balance Wp / (-Wrr).
# T4: the mode table (F: U*, M1: f U*, M2: (1 - f) U*, Z: 0) against 1189 / 1190 (SRET 1 + XRET 0 = M2 at U0 = 0.05 U*_H).  -> out/ana1390.txt.
import os, math, tarfile, numpy as np
DD = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
me, mp = 1.0, 1836.15267343
pairs = {'H': (mp, me), 'Ps': (me, me), '3:1': (3.0, 1.0)}
P('T1 tozsamosc (m1^2 + m2^2)/M^2 = 1 - 2 mu/M:')
t1 = True
for k, (m1, m2) in pairs.items():
    M = m1 + m2; mu = m1 * m2 / M; a = (m1 ** 2 + m2 ** 2) / M ** 2; b = 1 - 2 * mu / M; t1 &= abs(a - b) <= 1e-15
    P(f'  {k}: mu/M {mu / M:.9f}, (m1^2 + m2^2)/M^2 {a:.15f}, 1 - 2 mu/M {b:.15f}')
f = {k: 1 - 2 * (m1 * m2 / (m1 + m2)) / (m1 + m2) for k, (m1, m2) in pairs.items()}
# runs: (section, member, pair, mode, U* full pair [Ha], U0 [Ha]) -- U* and U0 as in the original analyses
RUNS = [('1117', 'A125_F0', 'H', 'M1', 1.77978e-7, 1.25 * 1.77978e-7), ('1117', 'A125_F1', 'H', 'M1', 1.77978e-7, 1.25 * 1.77978e-7),
        ('1117', 'A225_F0', 'H', 'M1', 1.77978e-7, 2.25 * 1.77978e-7), ('1117', 'A225_F1', 'H', 'M1', 1.77978e-7, 2.25 * 1.77978e-7),
        ('1186', 'B080', 'Ps', 'M1', 8.90528e-8, 0.8 * 8.90528e-8), ('1186', 'A125', 'Ps', 'M1', 8.90528e-8, 1.25 * 8.90528e-8),
        ('1186', 'A225', 'Ps', 'M1', 8.90528e-8, 2.25 * 8.90528e-8), ('1187', 'S125', 'Ps', 'M1', 8.90528e-8, 1.25 * 4.45264e-8),
        ('1188', 'X125', 'Ps', 'F', 8.90528e-8, 1.25 * 8.90528e-8), ('1188', 'X225', 'Ps', 'F', 8.90528e-8, 2.25 * 8.90528e-8),
        ('1254', 'K125', '3:1', 'M1', 1.335792e-7, 1.25 * 0.625 * 1.335792e-7)]
cache = {}
def load(sec, name):
    if sec not in cache:
        cache[sec] = tarfile.open(os.path.join(DD, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz'))
    ls = cache[sec].extractfile(f'runs/{name}.txt').read().decode().splitlines()
    hd = [l for l in ls if l.startswith('# k t ')][0].split()[1:]; a = np.array([[float(x) for x in l.split()] for l in ls if l and l[0].isdigit()])
    return {h: a[:, i] for i, h in enumerate(hd)}
P('T2 prog z opoznienia fazy w biegach, ktore trzymaja (X = <sin thps> U0, t > 1e4):')
t2 = True; dev = []
for sec, name, pr, mode, us, u0 in RUNS:
    c = load(sec, name); u = c['t'] > 1e4; s = np.sin(c['thps'][u]); blk = np.array_split(s, 10)
    sm = float(s.mean()); se = float(np.std([b.mean() for b in blk], ddof=1) / math.sqrt(10))
    fm, fe = sm * u0 / us, se * u0 / us; fp = f[pr] if mode == 'M1' else 1.0
    pw = float(c['Wp'][u].mean() / (-c['Wrr'][u].mean())); ok = abs(fm / fp - 1) <= 0.07; t2 &= ok; dev.append((fm / fp - 1, fe / fp))
    alt = (1.0 if mode == 'M1' else f[pr])
    P(f'  {sec} {name:8s} {pr:3s} {mode:2s} U0/U* {u0 / us:.4f}: <sin> {sm:+.4f} +- {se:.4f}; f_meas {fm:.4f} +- {fe:.4f} wobec f trybu {fp:.4f} '
      f'({100 * (fm / fp - 1):+.1f} %); alternatywa {alt:.4f} ({100 * (fm / alt - 1):+.1f} %); Wp/(-Wrr) {pw:.3f}; zgodne do 7 %: {ok}')
d = np.array([x[0] for x in dev]); e = np.array([x[1] for x in dev])
P(f'  odchylki f_meas / f - 1: srednia {100 * d.mean():+.2f} %, min {100 * d.min():+.2f} %, max {100 * d.max():+.2f} %; '
  f'|odchylka| / blad blokowy: mediana {np.median(np.abs(d) / e):.1f}')
P('T4 tabela trybow (prog w jednostkach U* pary): F 1; M1 f = 1 - 2 mu/M; M2 1 - f = 2 mu/M; Z 0')
uH = 0.05
m2H, m2Ps = 1 - f['H'], 1 - f['Ps']; usPs_over_usH = 0.5 * (1 + me / mp)   # U*(Ps)/U*(H) = mu_Ps / mu_H
u0_over_usPs = uH / usPs_over_usH
hH = uH >= m2H; hPs = u0_over_usPs >= m2Ps
P(f'  1189 / 1190 (M2, U0 = 0,05 U*_H): wodor prog M2 {m2H:.5f} U*_H -> {"trzyma" if hH else "spada"}; Ps prog M2 {m2Ps:.3f} U*_Ps, U0 = '
  f'{u0_over_usPs:.4f} U*_Ps -> {"trzyma" if hPs else "spada"} (zmierzone: wodor F = 0 / F = 1 trzyma, Ps spada)')
t4 = hH and not hPs
for k, v in (('T1', t1), ('T2 (GLOWNA)', t2), ('T4', t4)): P(f'{k}: {"TAK" if v else "NIE"}')
P('kanaly: wodor F = 0 i F = 1 osobno (1117); Ps bez spinu w 1186 - 1188 (p-Ps = o-Ps z konstrukcji), w 1189 / 1190 p-Ps i o-Ps osobno')
if not os.environ.get('NOWRITE'): open(os.path.join(DD, 'out', 'ana1390.txt'), 'w').write('\n'.join(OUT) + '\n')
