# audit 1445: H0 (engine diff = 1444), V1 (default validation 72/72), V2 (loop validation 72/72), report.
import subprocess, re, difflib
ROOT = '/home/teddy/Projekty/CREM-QI/'
D = ROOT + 'audits/data/section-1445/out/'
ENG = ['modules/electrodynamics.hpp', 'modules/crem_collapse.hpp']

def git(*a):
    return subprocess.run(['git', '-C', ROOT] + list(a), capture_output=True, text=True).stdout

code = 'HEAD'  # code commit or later (no engine change after it)
d1444 = git('diff', 'a2fbbd91', '2e9820c4', '--', *ENG)
d1445 = git('diff', 'a2fbbd91', code, '--', *ENG)
mk = open(ROOT + 'Makefile').read()
main_rule = re.search(r'\$\(TARGET\):.*?\n\n', mk, re.S).group(0)
probe = open(ROOT + 'audits/data/section-1439/p1439.cpp').read()
h0 = (d1444 == d1445 and len(d1444) > 0
      and 'FIELD_VALIDATION' not in main_rule and 'maxwell_validation' not in probe)
print('H0: diff silnika 1445 == 1444 (%d B) %s; glowne binarium i sonda bez maxwell_validation -> %s'
      % (len(d1445), d1444 == d1445, 'TAK' if h0 else 'NIE'))

def verdict(f):
    t = open(D + f).read()
    enf = re.search(r'Enforced checks:\s+(\d+)/(\d+)', t)
    ex = re.search(r'EXIT (\d+)', t)
    mm = re.search(r'moving magnetization \((\w+)\): (\S+)', t)
    sc = re.search(r'reg-radius scan \.5/1/2 residual: (.*)', t)
    fails = re.findall(r'FAILED: (\S+)', t)
    return t, enf.groups() if enf else None, ex.group(1) if ex else None, mm.groups() if mm else None, sc.group(1) if sc else None, fails

res = {}
for key, f in [('V1', 'validation1445_default.txt'), ('V2', 'validation1445_loop.txt')]:
    t, enf, ex, mm, sc, fails = verdict(f)
    res[key] = (t, enf, ex, mm, sc, fails)
    print('%s %s: checks %s, EXIT %s, FAILED %s; moving magnetization %s; reg-radius scan %s'
          % (key, f, '/'.join(enf) if enf else '?', ex, fails, mm, sc))
v1 = res['V1'][1] == ('72', '72') and res['V1'][2] == '0' and res['V1'][3] and res['V1'][3][0] == 'point'
v2 = res['V2'][1] == ('72', '72') and res['V2'][2] == '0' and res['V2'][3] and res['V2'][3][0] == 'loop'
print('V1 (GLOWNA): domyslna 72/72 PASS EXIT 0, galaz punkt -> %s' % ('TAK' if v1 else 'NIE'))
print('V2: z petla 72/72 PASS EXIT 0, galaz petla -> %s' % ('TAK' if v2 else 'NIE'))
print('== raport: roznice wobec validation1438.txt')
base = open(ROOT + 'audits/data/section-1438/out/validation1438.txt').read().splitlines()
for key in ('V1', 'V2'):
    dl = [l for l in difflib.unified_diff(base, res[key][0].splitlines(), lineterm='', n=0)
          if l[:1] in '+-' and not l.startswith(('+++', '---'))]
    print('  %s: linii roznych %d' % (key, len(dl)))
    for l in dl:
        print('    ' + l)
