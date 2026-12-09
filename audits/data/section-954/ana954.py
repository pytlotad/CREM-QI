# Audit 954: closure of L1 -- rules H954r, e + report (pre-registered in prereg954.txt).  No runs; archives 952 / 953.  Written after the prereg.
import os, sys, re, subprocess, tarfile, numpy as np
D = os.path.dirname(os.path.abspath(__file__)); W = os.environ.get('ANA_W', '/tmp/claude-1000/-home-teddy-Projekty-CREM-QI/4fa83d5c-8878-4cfd-898e-1a9b53a01ab2/scratchpad/x954')
pr = print; CHS = ('Z', 'F0', 'F1', 'pPs', 'oPs')
def unpack(sec):
    d = os.path.join(W, sec)
    if not os.path.isdir(os.path.join(d, 'runs')):
        os.makedirs(d, exist_ok=True)
        with tarfile.open(os.path.join(D, '..', f'section-{sec}', 'runs', f'runs{sec}.tar.xz')) as tf: tf.extractall(d, filter='data')
    return os.path.join(d, 'runs')
pr("=== H954r: ana952 / ana953 na archiwach = out/ana952.txt / out/ana953.txt bajtowo ===")
okr = True; OUT = {}
for sec in ('952', '953'):
    o = unpack(sec); env = dict(os.environ, ANA_O=o, LC_ALL='C')
    got = subprocess.run([sys.executable, os.path.join(D, '..', f'section-{sec}', f'ana{sec}.py')], env=env, capture_output=True).stdout
    ref = open(os.path.join(D, '..', f'section-{sec}', 'out', f'ana{sec}.txt'), 'rb').read(); same = got == ref; okr &= same; OUT[sec] = got.decode()
    pr(f"  ana{sec}: {'IDENT' if same else 'ROZNE'} ({len(got)} / {len(ref)} B)")
pr(f"H954r: {'TAK' if okr else 'NIE'}")
pr("=== (iv'): r_k = E_k / E_B(J_k) - 1, E_B(J) = -mu / (2 J^2); granica liniowa k -> 0 r0; J - n ===")
K = {1: [0.5, 1.0, 2.0], 2: [2.0, 4.0, 8.0]}; R = {}
for l in OUT['952'].splitlines():
    m = re.match(r'  (\w+) \((\d), (\S+)\): (.*)E_B (\S+)', l)
    if not m: continue
    ch, n, Lt, body, EB = m.groups(); n = int(n); EB = float(EB)
    rows = [(float(E), float(dJ)) for E, dJ in re.findall(r'E (-[\d.]+) L_k \S+ J - n (\S+)', body)]
    rk = [E / (EB * n * n / (n + dJ) ** 2) - 1 for E, dJ in rows]; r0 = np.polyfit(K[n], rk, 1)[1]; R[(ch, n, Lt)] = r0
    pr(f"  {ch} ({n}, {Lt}): r_k " + ' / '.join(f"{x:+.3e}" for x in rk) + f" | r0 {r0:+.3e} | J - n " + ' / '.join(f"{dJ:+.2e}" for _, dJ in rows))
pr("=== H954e (GLOWNA E, bramka (iv')): |r0| <= 1e-4 (trzy stany), |r0(2, 1/2) - r0(2, 3/2)| <= 1e-5 ===")
oke = {}
for ch in CHS:
    rs = [R.get((ch, n, Lt)) for n, Lt in ((1, '1/2'), (2, '1/2'), (2, '3/2'))]
    if None in rs: oke[ch] = False; pr(f"  {ch}: brak"); continue
    dL = abs(rs[1] - rs[2]); oke[ch] = all(abs(x) <= 1e-4 for x in rs) and dL <= 1e-5
    pr(f"  {ch}: max |r0| {max(abs(x) for x in rs):.3e} | roznica L {dL:.3e} -> {'T' if oke[ch] else 'N'}")
pr(f"H954e (GLOWNA E): " + ', '.join(f"{c} {'T' if oke[c] else 'N'}" for c in CHS) + f" -> {'TAK' if all(oke.values()) else 'NIE'}")
pr("=== bilans bramki L1 per kanal: (i) / (ii) / (iii) z 953, (iv') z 954 ===")
v = {k: re.search(rf'^{k}.*?: (.*) -> (TAK|NIE)$', OUT['953'], re.M) for k in ('H953i \\(GLOWNA I\\)', 'H953l', 'H953m')}
for ch in CHS:
    g = [re.search(rf'{ch} ([TN])', v[k].group(1)).group(1) for k in v]
    pr(f"  {ch}: (i) {g[0]} (ii) {g[1]} (iii) {g[2]} (iv') {'T' if oke[ch] else 'N'}")
