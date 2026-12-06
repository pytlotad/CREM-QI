# Audit 927: rules H927b, h, s, z, a, c + report (pre-registered in prereg927.txt).  Written before the results.
# Free-orbit runs (KAPPA = KAPR = 0): y_orb = J_tot - Jr - L, spin s = (MS1 Phi1 + MS2 Phi2) / 2 pi, y_def = y_orb - s, p; last 20 % of cycles.
import os, sys, math, tarfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); O = sys.argv[1] if len(sys.argv) > 1 else os.path.join(D, 'out', 'runs'); pr = lambda *a: print(*a, flush=True); TW = 2 * math.pi
CH = {'H': ('Z', 'F0', 'F1'), 'P': ('pPs', 'oPs')}; ARM = {'Z': 'Q', 'F0': 'F', 'F1': 'F', 'pPs': 'P', 'oPs': 'P'}; ARMS = ('NX', 'NL', 'NB', 'NC'); ST = ((1, 'k10'), (2, 'k40'))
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
    i0 = int(0.8 * k); t = lambda x: x[i0:].mean(); p = t(c['dtheta-2pi']) / TW; s = (h['MS1'] * c['Phi1'] + h['MS2'] * c['Phi2']) / TW
    yo = c['J_tot'] - c['Jr'] - c['L']
    return dict(st=st, short=False, p=p, yo=t(yo), s=t(s), yd=t(yo - s), e2=h['MS2'] * t(c['Phi2']) / TW, dJ=t(c['dJ']), dr=c['J_tot'][-1] - c['J_tot'][i0],
                L=t(c['L']), Jr=t(c['Jr']), E=t(c['E']), ncyc=k)
ARC = {}
with tarfile.open(os.path.join(D, '..', 'section-926', 'runs', 'runs926.tar.xz'), 'r|xz') as tf:
    for m in tf:
        if m.name.endswith('.txt'): ARC[os.path.basename(m.name)[:-4]] = tf.extractfile(m).read()
pr("=== H927b: K (linie F 926 1S Z, 2S Z) = archiwum 926 bajtowo ===")
nb = 0
for n, kt in ST:
    b = nm('H', 'Z', n, kt); p = os.path.join(O, f"K_{b}.txt"); g = os.path.exists(p) and open(p, 'rb').read() == ARC[b]; nb += g; pr(f"  K_{b}: {'IDENT' if g else 'ROZNE / brak'}")
pr(f"H927b: {'TAK' if nb == 2 else 'NIE'} ({nb} / 2)")
RI = {('926', sp, ch, n): info(ARC[nm(sp, ch, n, kt)].decode().splitlines()) for sp in CH for ch in CH[sp] for n, kt in ST}
for a in ARMS:
    for sp in CH:
        for ch in CH[sp]:
            for n, kt in ST:
                p = os.path.join(O, f"{a}_{nm(sp, ch, n, kt)}.txt")
                if os.path.exists(p): RI[(a, sp, ch, n)] = info(open(p))
pr("=== per bieg: y_orb / p = (J_tot - Jr - L) / p, s / p, y_def / p, MS2 Phi2 / 2 pi / p, dJ / p, dryf J_tot (20 %) ===")
for a in ('926',) + ARMS:
    for sp in CH:
        for ch in CH[sp]:
            for n, _ in ST:
                r = RI.get((a, sp, ch, n))
                if r is None: pr(f"  {a:3s} n{n} {sp} {ch:3s}: brak"); continue
                if r['short']: pr(f"  {a:3s} n{n} {sp} {ch:3s}: {r['st']}"); continue
                pr(f"  {a:3s} n{n} {sp} {ch:3s}: p {r['p']:.4e} | y_orb/p {r['yo'] / r['p']:+.4f} s/p {r['s'] / r['p']:+.4f} y_def/p {r['yd'] / r['p']:+.4f} e2/p {r['e2'] / r['p']:+.4f}"
                   f" dJ/p {r['dJ'] / r['p']:+.4f} | dryf {r['dr']:+.1e} L {r['L']:.6f} Jr {r['Jr']:.6f} E {r['E']:+.8f} | cykle {r['ncyc']}" + (f" | {r['st']}" if r['st'] else ''))
ok = lambda r: r is not None and not r['short'] and not r['st']
pr("=== H927h: 0 STOP; |dryf J_tot| <= 1e-5 (wodor) ===")
bad = [k for k, r in RI.items() if k[0] in ARMS and (not ok(r) or (k[1] == 'H' and abs(r['dr']) > 1e-5))]; nall = sum(1 for k in RI if k[0] in ARMS)
pr(f"H927h: {'TAK' if not bad and nall == 40 else 'NIE'} ({nall} biegow, zle {bad})")
def rule(lab, test):
    o = {}
    for ch in CH['H']:
        try: o[ch] = bool(test(ch))
        except (TypeError, KeyError, ZeroDivisionError): o[ch] = False
    pr(f"{lab}: " + ', '.join(f"{c} {'T' if o[c] else 'N'}" for c in CH['H']) + f" -> {'TAK' if all(o.values()) else 'NIE'}")
R = lambda a, ch, n, key: RI[(a, 'H', ch, n)][key] / RI[(a, 'H', ch, n)]['p']
pr("=== H927s: F: MS2 Phi2 / 2 pi / p w [0,48; 0,52] i |(y_def(F) - y_def(Z)) / p + s / p| <= 0,01, kazde ramie, 1S i 2S ===")
def ts(ch):
    if ch == 'Z': return all(abs(R(a, 'Z', n, 's')) == 0 for a in ARMS for n, _ in ST)
    return all(0.48 <= R(a, ch, n, 'e2') <= 0.52 and abs((RI[(a, 'H', ch, n)]['yd'] - RI[(a, 'H', 'Z', n)]['yd']) / RI[(a, 'H', ch, n)]['p'] + R(a, ch, n, 's')) <= 0.01
               for a in ARMS for n, _ in ST)
rule('H927s', ts)
pr("=== H927z (GLOWNA Z): NB |y_orb / p| <= 0,02 w 1S i 2S ===")
for ch in CH['H']: pr(f"  {ch:3s}: " + ' '.join(f"n{n} {R('NB', ch, n, 'yo'):+.4f}" if ok(RI.get(('NB', 'H', ch, n))) else f"n{n} brak" for n, _ in ST))
rule('H927z', lambda ch: all(abs(R('NB', ch, n, 'yo')) <= 0.02 for n, _ in ST))
pr("=== H927a: dokladnie jedno z NX, NL ma |y_orb / p| <= 0,02 w 1S ===")
for ch in CH['H']: pr(f"  {ch:3s}: 926 {R('926', ch, 1, 'yo'):+.4f} " + ' '.join(f"{a} {R(a, ch, 1, 'yo'):+.4f}" if ok(RI.get((a, 'H', ch, 1))) else f"{a} brak" for a in ARMS))
rule('H927a', lambda ch: sum(abs(R(a, ch, 1, 'yo')) <= 0.02 for a in ('NX', 'NL')) == 1)
pr("=== H927c: |y_orb(NC) - y_orb(926)| / p <= 0,01 w 1S i 2S ===")
rule('H927c', lambda ch: all(abs(R('NC', ch, n, 'yo') - R('926', ch, n, 'yo')) <= 0.01 for n, _ in ST))
pr("=== RAPORT Ps: y_orb / p, s / p, dJ / p ===")
for a in ('926',) + ARMS:
    for ch in CH['P']:
        pr(f"  {a:3s} {ch:3s}: " + ' '.join(f"n{n} y_orb/p {RI[(a, 'P', ch, n)]['yo'] / RI[(a, 'P', ch, n)]['p']:+.4f} s/p {RI[(a, 'P', ch, n)]['s'] / RI[(a, 'P', ch, n)]['p']:+.4f} dJ/p {RI[(a, 'P', ch, n)]['dJ'] / RI[(a, 'P', ch, n)]['p']:+.4f}"
                                        if ok(RI.get((a, 'P', ch, n))) else f"n{n} brak" for n, _ in ST))
