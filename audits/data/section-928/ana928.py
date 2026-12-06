# Audit 928: rules H928b, h, n, c + report (pre-registered in prereg928.txt).  Written before the results.
# y_orb = J_tot - Jr - L, I_kor = Lth - L (1 + p), I_id = A - Jr - Lth (all over p), Lmax - Lmin; last 20 % of cycles.
import os, sys, math, tarfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = sys.argv[1] if len(sys.argv) > 1 else os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True); TW = 2 * math.pi
CH = {'H': ('Z', 'F0', 'F1'), 'P': ('pPs', 'oPs')}; ARM = {'Z': 'Q', 'F0': 'F', 'F1': 'F', 'pPs': 'P', 'oPs': 'P'}; ST = ((1, 'k10'), (2, 'k40')); ARMS = ('P', 'H2', 'H4')
nm = lambda sp, ch, n, kt: f"F_P_{ARM[ch]}_{sp}_{ch}_n{n}_L1_q10_{kt}"
def load(lines):
    hdr = {}; rows = []; cols = None; stop = None
    for ln in lines:
        if isinstance(ln, bytes): ln = ln.decode()
        if ln.startswith('# 871'): t = ln.split()[2:]; hdr = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif ln.startswith('# k t'): cols = ln.split()[1:]
        elif ln.startswith('# STOP'): stop = ln.strip()[2:]
        elif not ln.startswith('#') and ln.strip(): rows.append([float(x) for x in ln.split()])
    q = np.array(rows) if rows else np.zeros((0, len(cols))); return hdr, {c: q[:, i] for i, c in enumerate(cols)}, stop
def info(lines):
    h, c, st = load(lines); k = len(c['t'])
    if k < 10: return dict(st=st or 'za malo cykli', short=True)
    i0 = int(0.8 * k); t = lambda x: x[i0:].mean(); pp = c['dtheta-2pi'] / TW; p = t(pp)
    r = dict(st=st, short=False, p=p, yo=t(c['J_tot'] - c['Jr'] - c['L']), dr=c['J_tot'][-1] - c['J_tot'][i0], ncyc=k, H=h['H'])
    if 'Lth' in c: r.update(ik=t(c['Lth'] - c['L'] * (1 + pp)), ii=t(c['A'] - c['Jr'] - c['Lth']), dL=t(c['Lmax'] - c['Lmin']))
    return r
ARC = {}
with tarfile.open(os.path.join(D, '..', 'section-926', 'runs', 'runs926.tar.xz'), 'r|xz') as tf:
    for m in tf:
        if m.name.endswith('.txt'): ARC[os.path.basename(m.name)[:-4]] = tf.extractfile(m).read()
pr("=== H928b: K (LTH 0) bajtowo jak 926; P (LTH 1) po usunieciu 3 kolumn i naglowka 928 bajtowo jak 926 ===")
nk = npp = 0
for n, kt in ST:
    b = nm('H', 'Z', n, kt); p = os.path.join(O, f"K_{b}.txt"); g = os.path.exists(p) and open(p, 'rb').read() == ARC[b]; nk += g; pr(f"  K_{b}: {'IDENT' if g else 'ROZNE / brak'}")
for sp in CH:
    for ch in CH[sp]:
        for n, kt in ST:
            b = nm(sp, ch, n, kt); p = os.path.join(O, f"P_{b}.txt"); g = False
            if os.path.exists(p):
                a = [x for x in open(p).read().split('\n') if not x.startswith('# 928')]; z = ARC[b].decode().split('\n'); g = len(a) == len(z)
                if g:
                    for x, y in zip(a, z):
                        if x.startswith('# k t'): g &= x == y + ' Lth Lmin Lmax'
                        elif x.startswith('#') or not x.strip(): g &= x == y
                        else: g &= x.rsplit(' ', 3)[0] == y
            npp += g
            if not g: pr(f"  P_{b}: ROZNE / brak")
pr(f"H928b: K {nk} / 2, P {npp} / 10 -> {'TAK' if nk == 2 and npp == 10 else 'NIE'}")
RI = {}
for a in ARMS:
    for sp in CH:
        for ch in CH[sp]:
            for n, kt in ST:
                p = os.path.join(O, f"{a}_{nm(sp, ch, n, kt)}.txt")
                if os.path.exists(p): RI[(a, sp, ch, n)] = info(open(p))
ok = lambda r: r is not None and not r['short'] and not r['st']
pr("=== per bieg (na p): y_orb, I_kor = Lth - L (1 + p), I_id = A - Jr - Lth, (Lmax - Lmin) / p, dryf J_tot ===")
for a in ARMS:
    for sp in CH:
        for ch in CH[sp]:
            for n, _ in ST:
                r = RI.get((a, sp, ch, n))
                if r is None: continue
                if r['short']: pr(f"  {a:2s} n{n} {sp} {ch:3s}: {r['st']}"); continue
                pr(f"  {a:2s} n{n} {sp} {ch:3s}: H {r['H']:.5f} p {r['p']:.5e} | y_orb {r['yo'] / r['p']:+.4f} I_kor {r['ik'] / r['p']:+.4f} I_id {r['ii'] / r['p']:+.4f}"
                   f" | dL / p {r['dL'] / r['p']:.3f} | dryf {r['dr']:+.1e} | cykle {r['ncyc']}" + (f" | {r['st']}" if r['st'] else ''))
pr("=== H928h: 0 STOP; |dryf J_tot| <= 1e-5 (wodor) ===")
bad = [k for k, r in RI.items() if not ok(r) or (k[1] == 'H' and abs(r['dr']) > 1e-5)]
pr(f"H928h: {'TAK' if not bad and len(RI) == 25 else 'NIE'} ({len(RI)} biegow, zle {bad})")
def rule(lab, test):
    o = {}
    for ch in CH['H']:
        try: o[ch] = bool(test(ch))
        except (TypeError, KeyError, ZeroDivisionError): o[ch] = False
    pr(f"{lab}: " + ', '.join(f"{c} {'T' if o[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(o.values()) else 'NIE'}")
V = lambda a, ch, n, key: RI[(a, 'H', ch, n)][key] / RI[(a, 'H', ch, n)]['p']
pr("=== H928n (GLOWNA N): y_orb(H2) / y_orb(P) <= 0,35 w 1S ===")
def safe(f):
    try: f()
    except (TypeError, KeyError, ZeroDivisionError): pr("  brak")
for ch in CH['H']:
  safe(lambda: pr(f"  {ch:3s}: y_orb P {V('P', ch, 1, 'yo'):+.4f} H2 {V('H2', ch, 1, 'yo'):+.4f} H4 {V('H4', ch, 1, 'yo'):+.4f} | H2 / P {V('H2', ch, 1, 'yo') / V('P', ch, 1, 'yo'):+.4f}"
       f" H4 / H2 {V('H4', ch, 1, 'yo') / V('H2', ch, 1, 'yo'):+.4f}"))
rule('H928n', lambda ch: V('H2', ch, 1, 'yo') / V('P', ch, 1, 'yo') <= 0.35)
pr("=== H928c (GLOWNA C): P 1S |I_kor / p| >= 0,10 i |I_id / p| <= 0,02 ===")
for ch in CH['H']: safe(lambda: pr(f"  {ch:3s}: " + ' '.join(f"{a}: I_kor {V(a, ch, 1, 'ik'):+.4f} I_id {V(a, ch, 1, 'ii'):+.4f}" for a in ARMS)))
rule('H928c', lambda ch: abs(V('P', ch, 1, 'ik')) >= 0.10 and abs(V('P', ch, 1, 'ii')) <= 0.02)
pr("=== RAPORT 2S (wodor) i Ps (na p) ===")
for sp, chs in (('H', CH['H']), ('P', CH['P'])):
    for ch in chs:
        for n, _ in ST:
            if sp == 'H' and n == 1: continue
            pr(f"  {sp} {ch:3s} n{n}: " + ' '.join(f"{a}: y_orb {RI[(a, sp, ch, n)]['yo'] / RI[(a, sp, ch, n)]['p']:+.4f} I_kor {RI[(a, sp, ch, n)]['ik'] / RI[(a, sp, ch, n)]['p']:+.4f} I_id {RI[(a, sp, ch, n)]['ii'] / RI[(a, sp, ch, n)]['p']:+.4f}"
                                                for a in ARMS if ok(RI.get((a, sp, ch, n)))))
