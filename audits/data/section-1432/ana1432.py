# Audit 1432: K1/K2 from the regression file, K3 from the probe, K4 report of the contact-barrier runs, K5 validation.
import os, re
OUT = '/home/teddy/Projekty/CREM-QI/audits/data/section-1432/out'
reg = [l.split() for l in open(OUT + '/regression1432.txt') if l.strip()]
k1 = [l for l in reg if l[0] == 'K1']; k2 = [l for l in reg if l[0] == 'K2']; k4 = [l for l in reg if l[0] == 'K4']
for l in reg: print('  ' + ' '.join(l))
K1 = len(k1) == 8 and all(l[-1] == 'SAME' for l in k1)
K2 = len(k2) == 6 and all(l[-1] == 'SAME' for l in k2)
print('K1 (GLOWNA):', 'TAK' if K1 else 'NIE'); print('K2:', 'TAK' if K2 else 'NIE')

exp = {'H': 193.303539, 'Ps': 193.303539, 'Mu': 193.303539, 'muH': 0.934886, 'MuMu': 0.934886, 'ppbar': 0.293680, 'tautau': 0.055525}
ok3 = True; rows = {}
for line in open(OUT + '/p1432.txt'):
    f = line.split(); rows[f[0]] = (float(f[5]), int(f[-1]))  # poprawka po fakcie (1432 U1): pole 5 = wartosc w fm
for p, v in exp.items():
    fm, bits = rows[p]
    good = abs(fm / v - 1) <= 1e-3 and (bits == 1 if p == 'Ps' else True)
    ok3 &= good; print('  %-7s %.6f fm (ocz. %.6f) bity_Ps %d %s' % (p, fm, v, bits, 'ok' if good else 'NIE'))
el = [l.split() for l in open(OUT + '/p1432_el.txt')]
ok3 &= all(abs(float(f[5]) - 193.303539) < 1e-5 for f in el)
print('K3:', 'TAK' if ok3 else 'NIE', '(wylacznik: wszystkie 193,30 fm)' )

print('== K4 (raport): wejscia i tau w orbitach')
def parse(fn):
    t = open(OUT + '/' + fn).read(); res = {}
    for ch in ('para', 'ortho'):
        m = re.search(r'^  ' + ch + r' ?: contact entries (\d+)/(\d+), entry rate ([\d.e+-]+) /orbit(.*)$', t, re.M)  # poprawka po fakcie (1432 U1): tau szukane w reszcie linii
        tm = re.search(r'tau = ([\d.e+-]+) orbits', m.group(4)) if m else None
        res[ch] = (m.group(1), m.group(2), m.group(3), tm.group(1) if tm else None) if m else None
    r = re.search(r'r <= r\* = ([\d.e+-]+) m', t)
    return res, (r.group(1) if r else None)
for fn in sorted(os.listdir(OUT)):
    if not re.match(r'(old|new|new_el)_(cb|7)\w+\.txt$', fn): continue
    res, r = parse(fn)
    ratio = ''
    try:
        ratio = 'tau_o/tau_p = %.4g' % (float(res['ortho'][3]) / float(res['para'][3]))
    except Exception:
        ratio = 'tau_o/tau_p: brak (kanal bez wejsc)'
    print('  %-18s r* %s  para %s  ortho %s  %s' % (fn, r, res['para'], res['ortho'], ratio))

v = OUT + '/validation1432.txt'
if os.path.exists(v):
    t = open(v).read(); ok = 'validation verdict: PASS' in t and 'EXIT 0' in t
    print('K5:', 'TAK' if ok else 'NIE')
else:
    print('K5: czeka na walidacje autora')
