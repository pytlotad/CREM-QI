# Audit 1426: verdicts H1426p, s, w, n (local1426 defaults SPSH / HFCS for SPHI pairs).
import tarfile
D = '/home/teddy/Projekty/CREM-QI/audits/data/'; O = D + 'section-1426/out/runs/'
def rd(n): return open(O + n + '.txt').read()
P = print; ok = {}
def pairs(keys):
    a = True
    for k in keys:
        x, y = rd('D%sn_%s' % k), rd('D%so_%s' % k); s = x == y; a &= s
        P('D%s %s: nowy = stary bajtowo: %s (%d / %d B)' % (k[0], k[1], s, len(x), len(y)))
    return a
ok['p'] = pairs([('1', c) for c in ('A_Ps_o', 'A_Ps_p', 'R_Ps_o', 'R_Ps_p')])
ok['s'] = pairs([('3', f) for f in ('F0', 'F1')])
ok['w'] = pairs([('4', f) for f in ('F0', 'F1')])
arch = {}
with tarfile.open(D + 'section-1325/runs/runs1325_H.tar.xz', 'r:xz') as t:
    for m in t:
        n = m.name.split('/')[-1]
        if n in ('A_H_F0.txt', 'A_H_F1.txt'): arch[n[:-4]] = t.extractfile(m).read().decode()
def data(s): return [l for l in s.splitlines() if not l.startswith('#')]
nok = True
for f in ('F0', 'F1'):
    new = rd('D2_A_H_' + f); a, b = data(new), data(arch['A_H_' + f]); same = a == b
    c = [l for l in new.splitlines() if l.startswith('# 1424 contacts')]
    c0 = len(c) == 1 and c[0].split()[3] == '0'
    first = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), None)
    P('D2 2P %s: wiersze danych = archiwum 1325: %s (%d / %d; pierwsza roznica %s); %s; END %s' % (f, same, len(a), len(b), first, c, '# END' in new))
    nok &= same and c0
ok['n'] = nok
P('H1426p %s; H1426s (GLOWNA) %s; H1426w %s; H1426n %s' % tuple('TAK' if ok[k] else 'NIE' for k in 'pswn'))
