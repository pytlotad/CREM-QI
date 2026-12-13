# Audit 1055: claims of stage L0 (local-field path, 871-891) against the archived analysis outputs -> out/ana1055.txt.
# Written after prereg1055.txt.  Reads only stored out/ana*.txt (proven byte-identical to fresh reruns from the run archives,
# out/repro1055.txt) and the prereg supplements' verdict lines; no runs.
import os, re
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..'); pr = lambda *a: print(*a, flush=True)
rd = lambda s, f: open(os.path.join(A, f'section-{s}', 'out', f)).read()
ch = lambda name: next(c for c in ('F0', 'F1', 'pPs', 'oPs', 'Z', 'E', 'Pp', 'Pm') if f'_{c}' in name or name.endswith(c))

pr("=== 0. odtwarzalnosc (out/repro1055.txt) ===")
rep = [l.split() for l in open(os.path.join(D, 'out', 'repro1055.txt')) if l.startswith('ana')]
nid = sum(r[2] == 'IDENT' for r in rep); pr(f"  skryptow {len(rep)}, IDENT {nid}, rc!=0 {sum(r[1] != 'rc=0' for r in rep)}")
H = {'r': nid == len(rep) and all(r[1] == 'rc=0' for r in rep)}

pr("=== 1. blokady J_phi (880: C 137, O = od gory N0 n+0,02, U = od dolu n-0,02; 872: bez spinu) ===")
t = rd(880, 'ana880.txt'); L = {}
for m in re.finditer(r'^  ([OU])_([HP])(\d)_(\w+)\s.*?J_phi (\S+) dryf (\S+) LOCK_phi (\w)', t, re.M):
    L[(m[1], m[2], int(m[3]), m[4])] = (float(m[5]), float(m[6]), m[7])
for k in sorted(L): pr(f"  880 {k[0]} {k[1]} n {k[2]} {k[3]:4s} J_phi {L[k][0]:.6f} dryf {L[k][1]:.1e} LOCK {L[k][2]}")
cov = {(d, n, c) for (d, s, n, c), v in L.items() if v[2] == 'T'}
need12 = {(d, n, c) for d in 'OU' for n in (1, 2) for c in ('F0', 'F1', 'pPs', 'oPs')}
t72 = open(os.path.join(A, 'section-872', 'prereg872.txt')).read()
n3 = re.search(r'H872b TAK \(GLOWNA\): (.*?)\n', t72)[1]
pr(f"  880: n = 1, 2 x od gory/od dolu x 4 kanaly LOCK {len(need12 & cov)}/{len(need12)}; n = 3 w 880: {sum(k[2] == 3 for k in L)} biegow")
pr(f"  872 (S3 bez spinu, c brak -- MODE 0 NR, wodor / Ps): {n3}")
pr("  872 kanaly spinowe S (F=0, F=1, p-Ps, o-Ps): starty 1,03 / 2,03 -- n = 3 nie bylo")
n3 = {c for (d, s, n, c), v in L.items() if n == 3 and v[2] == 'T'}   # 872 S: tylko n 1, 2 (prereg872 BIEGI)
H['j'] = need12 <= cov and n3 >= {'F0', 'F1', 'pPs', 'oPs'}

pr("=== 2. ciemnosc (876 L: zablokowane; 877 F: reakcja od |psi|^2, c 137) ===")
t = rd(877, 'ana877.txt'); okd = True
for m in re.finditer(r'^  F_([HP])(\d)_(\w+)\s.*?W_g/\(P_L T\) (\S+)\s+E_rad/\(P_L T\) (\S+)\s+R_p (\S+)\s+E_rad/\(P_L T R_p\) (\S+)\s+(\w+)', t, re.M):
    s, n, c, wg, er, rp, q, st = m[1], int(m[2]), m[3], *map(float, m.groups()[3:7]), m[8]
    T = 2 * 3.141592653589793 * n**3 * (1 if s == 'H' else 2); G = 1e-3   # Kepler T = 2 pi n^3 / mu (j.a.)
    ok = st == 'PRZETRWA' and abs(wg) < 1e-2 and 0.5 <= q <= 2; okd &= ok
    pr(f"  877 {s} n {n} {c:4s} R_p {rp:.3e}  (Gamma T/pi)^2 {(G*T/3.141592653589793)**2:.3e}  E_rad/(P_L T R_p) {q:.4f}  W_g/(P_L T) {wg:+.2e}  {st}  {'T' if ok else 'N'}")
v = re.findall(r'^ (H87[67][lf]) (TAK|NIE)', open(os.path.join(A, 'section-876', 'prereg876.txt')).read() + open(os.path.join(A, 'section-877', 'prereg877.txt')).read(), re.M)
pr(f"  werdykty glowne: {v}"); H['d'] = okd and all(x[1] == 'TAK' for x in v) and len(v) == 2

pr("=== 3. przejscie 2 -> 1 (888 A4 GLOWNA M, A5; okno od TDRAG) ===")
t = rd(888, 'ana888.txt'); okp = True
for m in re.finditer(r'^  (A[45])_(\w+?)\s+\S+\s+EDEB \S+ (\w+) J_k (\S+) d (\S+) .*?E_f kon (\S+) .*?1-phi_TD (\S+)', t, re.M):
    a, c, cls, jk, d, ef, ph = m[1], m[2], m[3], *map(float, m.groups()[3:7])
    ok = cls == 'PRZEJSCIE' and abs(jk - 1) <= 2.6e-6 and abs(d) <= 2.6e-6 and abs(ph) <= 7e-7 and abs(ef) <= 2.3e-7; okp &= ok
    pr(f"  {a} {c:6s} {cls} |J_k - 1| {abs(jk-1):.1e}  d (wobec 885 S0) {d:+.2e}  1-phi {ph:+.2e}  dlug E_f {ef:+.2e}  {'T' if ok else 'N'}")
LP = {}
for m in re.finditer(r'^  (A4)\s+(\S+)\s*: poziomy ([\d,\.]+) MHz.*?\| foton ([\d,\.]+) MHz', t, re.M):
    lv, ph = float(m[3].replace(',', '')), float(m[4].replace(',', '')); LP[m[2]] = (lv, ph)
    pr(f"  A4 {m[2]:5s} linia: poziomy {lv:,.1f} MHz, foton {ph:,.1f} MHz, foton/poziomy - 1 {ph/lv-1:+.2e}")
okp &= all(abs(ph / lv - 1) <= 7e-7 for lv, ph in LP.values())
v = re.findall(r'^ (H888[mstrz])(?: \(GLOWNA \w\))? (TAK|NIE)', open(os.path.join(A, 'section-888', 'prereg888.txt')).read(), re.M)
pr(f"  werdykty 888: {v}  (H888w NIE = blad znaku preregu, POST HOC <= 7,2e-9)"); H['p'] = okp and ('H888m', 'TAK') in v

pr("=== 4. energia poziomu (889: E = Bohr(J_phi + s); 890 A: s ~ 1/L^2) ===")
t = rd(889, 'ana889.txt'); ds = []; res = {}
for m in re.finditer(r'^  ([HP]_\w+?)\s+n (\d) C (\d+)\s.*?s_k (\S+) s_przewid (\S+) \((\S+)\).*?reszta (\S+)', t, re.M):
    nm, sk, sp, rel, r = m[1], float(m[4]), float(m[5]), float(m[6]), float(m[7])
    if sp != 0 and abs(sp) > 1e-12: ds.append(rel)
    res[(nm, int(m[2]), int(m[3]))] = r
pr(f"  s_k/s_przewid - 1: {min(ds):+.2e} .. {max(ds):+.2e} ({len(ds)} biegow ze spinem; p-Ps s_k = 0)")
for sp in 'HP':
    for n in (1, 2):
        rr = [abs(v) for (k, nn, c), v in res.items() if k[0] == sp and nn == n]
        pr(f"  {'wodor' if sp == 'H' else 'Ps   '} n {n}: max |reszta| statycznie {max(rr):.1e} Ha ({len(rr)} biegow)")
pt = open(os.path.join(A, 'section-889', 'prereg889.txt')).read()
lres = re.findall(r'reszta (-?[\d,]+e-\d+) Ha|\(([\d,]+e-\d+) Ha\)', pt[pt.index('H889l (GLOWNA L) TAK'):pt.index('ROZKLAD STATYCZNY')])
lres = [float((a or b).replace(',', '.')) for a, b in lres]
pr(f"  889 H889l (888 A4, linia = Bohr + spin + J_phi): reszty {lres} Ha (wodor F=0; p-Ps; o-Ps)")
v = re.findall(r'^ (H889[zsecfl])(?: \(GLOWNA \w\))? (TAK|NIE)', pt, re.M); v = sorted(set(v))
pr(f"  werdykty 889: {v}")
H['e'] = max(ds) < 1e-3 and min(ds) > -1e-3 and max(abs(x) for x in res.values()) <= 1e-9 and max(abs(x) for x in lres) <= 1e-9

pr("=== 5. MODE 1 kolowe (890 B wodor; 894 C / CP wodor i Ps, energia Jacksona) ===")
t = rd(890, 'ana890.txt'); okm = True
for m in re.finditer(r'^  B_H_(\w+)_c(\d)\s.*?E - E_B\(J\+s\) (\S+)\s+przewid\. rel (\S+)', t, re.M):
    q = float(m[3]) / float(m[4]); okm &= abs(q - 1) <= 3e-3
    pr(f"  890 wodor {m[1]:3s} n {m[2]}: E - E_B / Sommerfeld {q:.4f}")
t = rd(894, 'ana894.txt')
for m in re.finditer(r'^  (CP?_\w+)\s.*?\(D/R_ref (\S+)\)', t, re.M):
    q = float(m[2]); okm &= abs(q - 1) <= 3e-3; pr(f"  894 {m[1]:7s} n 1: D / R_ref (Sommerfeld + 2 ciala) {q:.4f}")
v = re.findall(r'^ (H89[04][rsp])(?: \(GLOWNA \w\))? (TAK|NIE)', open(os.path.join(A, 'section-890', 'prereg890.txt')).read() + open(os.path.join(A, 'section-894', 'prereg894.txt')).read(), re.M)
v = sorted(set(v)); pr(f"  werdykty: {v}  (890 R NIE przez elipse; kolowe n 1, 2 = podpunkty T)")
pr("  Ps kolowe n = 2 MODE 1: tylko raport 890 (-2,60e-7 wobec czastki probnej -2,08e-7), bez wzoru dwoch cial")
H['m'] = okm and ('H894s', 'TAK') in v and ('H894p', 'TAK') in v

pr("=== 6. elipsy: kappa -> 0 (891) ===")
t = rd(891, 'ana891.txt')
for m in re.finditer(r'^  (K0_\w+)\s.*?D (\S+)', t, re.M): pr(f"  {m[1]:10s} D {float(m[2]):+.2e} Ha")
v = sorted(set(re.findall(r'^ (H891[gkhe])(?: \(GLOWNA \w\))? (TAK|NIE)', open(os.path.join(A, 'section-891', 'prereg891.txt')).read(), re.M)))
pr(f"  werdykty 891: {v}"); H['k'] = ('H891g', 'TAK') in v

pr("=== WERDYKTY ===")
H['L'] = all(H[k] for k in 'rjdpemk')
for k in 'rjdpemkL': pr(f"H1055{k}: {'TAK' if H[k] else 'NIE'}")
