# Audit 1427: verdicts H1427p, b, n (input guards K1 / K2 / K3 of local1427).
import re
D = '/home/teddy/Projekty/CREM-QI/audits/data/section-1427/'; O = D + 'out/runs/'
RC = {m.group(1): int(m.group(2)) for m in re.finditer(r'^rc (\S+) (\d+)$', open(D + 'out/runs1427.log').read(), re.M)}
def err(n): return open(O + n + '.err').read()
def out(n): return open(O + n + '.txt').read()
P = print; ok = {}
sv = sorted(n for n in RC if n.startswith('P_'))
bad = [(n, RC[n], err(n).strip()[:120]) for n in sv if RC[n] != 0 or '1427 K' in err(n)]
P('P: %d linii przegladu, kod 0 bez komunikatu 1427: %d; odstepstwa: %s' % (len(sv), len(sv) - len(bad), bad))
ok['p'] = len(sv) == 52 and not bad
bb = True
for c in ('R_Ps_o', 'R_Ps_p', 'H_F0', 'H_F1', 'Mu_F0', 'Mu_F1', 'TM_o', 'TM_p'):
    a, b = out('B27_' + c), out('B26_' + c); s = a == b and RC['B27_' + c] == 0 and RC['B26_' + c] == 0 and '# END' in a; bb &= s
    P('B %s: local1427 = local1426 bajtowo: %s (%d / %d B, kod %d / %d, END %s)' % (c, a == b, len(a), len(b), RC['B27_' + c], RC['B26_' + c], '# END' in a))
ok['b'] = bb
want = {'N1': 'K1', 'N2': 'K1', 'N3': 'K2', 'N4': 'K2', 'N5': 'K3', 'N6': 'K3'}; nn = True
for n, k in want.items():
    e = err(n).strip(); rows = [l for l in out(n).splitlines() if l and not l.startswith('#')]
    s = RC[n] == 4 and ('1427 %s:' % k) in e and not rows; nn &= s
    P('%s: kod %d, oczekiwany %s, stderr "%s", wierszy danych %d -> %s' % (n, RC[n], k, e, len(rows), s))
ok['n'] = nn
P('H1427p (GLOWNA) %s; H1427b %s; H1427n %s' % tuple('TAK' if ok[k] else 'NIE' for k in 'pbn'))
