# Audit 1430: V1 rerun of the 1429 scan on the current tree, V2 call chain of the legacy contact barrier, V3 Compton-barrier uses.
import os, re, subprocess, sys
ROOT = '/home/teddy/Projekty/CREM-QI'
HERE = ROOT + '/audits/data/section-1430'
OUT = HERE + '/out'
S = '/tmp/claude-1000/s/069245006898/scratchpad'

# ---- V1: probe rebuilt from the same headers, ana1429.py unchanged except its OUT path (points here)
src = open(ROOT + '/audits/data/section-1429/ana1429.py').read()
src = src.replace("OUT = os.path.join(ROOT, 'audits/data/section-1429/out')", "OUT = %r" % OUT, 1)
assert ("OUT = %r" % OUT) in src
cc = subprocess.run('g++ -O2 -std=c++20 $(root-config --cflags) -I. -Imodules audits/data/section-1429/p1429.cpp -o %s/p1430 '
                    '$(root-config --libs)' % S, shell=True, cwd=ROOT, capture_output=True, text=True)
print('kompilacja sondy rc', cc.returncode)
with open(OUT + '/p1429.txt', 'w') as f:
    r = subprocess.run([S + '/p1430'], stdout=f, stderr=subprocess.PIPE, text=True)
print('sonda rc', r.returncode)
a = subprocess.run([sys.executable, '-B', '-c', src], capture_output=True, text=True)
open(OUT + '/ana1429_po1430.txt', 'w').write(a.stdout + a.stderr)
ver = {k: None for k in ('U1', 'U2', 'U3')}
for line in a.stdout.splitlines():
    m = re.match(r'^(U1|U2|U3)\b.*?:\s*(TAK|NIE.*)$', line)
    if m: ver[m.group(1)] = m.group(2); print('  ' + line)
v1 = all(v == 'TAK' for v in ver.values())
print('V1 (GLOWNA):', 'TAK' if v1 else 'NIE', ver)

# ---- V2: call chain
def lines(p): return open(p, encoding='utf-8', errors='replace').read().split('\n')
CA = ROOT + '/modules/contact_annihilation.hpp'; CI = ROOT + '/crem_interactions.cpp'
FN = re.compile(r'^inline\b[^(]*?\b(\w+)\s*\(')
def calls(name):
    res = []
    for p in sorted([os.path.join(ROOT, 'modules', x) for x in os.listdir(ROOT + '/modules') if x.endswith('.hpp')] + [CI]):
        fn = 'plik'
        for i, l in enumerate(lines(p), 1):
            m = FN.match(l)
            if m: fn = m.group(1)
            code = l.split('//')[0]
            if re.search(r'\b' + name + r'\s*\(', code) and not FN.match(l):
                res.append((os.path.relpath(p, ROOT), i, fn, l.strip()[:120]))
    return res
c1 = calls('estimateContactAnnihilation')
print('V2a wywolania estimateContactAnnihilation:', c1)
a_ok = bool(c1) and all(fn == 'runContactAnnihilationExperiment' for _, _, fn, _ in c1)
c2 = calls('runContactAnnihilationExperiment')
print('V2b wywolania runContactAnnihilationExperiment:', c2)
b_ok = False; gate_fn = None
if len(c2) == 1:
    rel, i, fn, _ = c2[0]
    L = lines(os.path.join(ROOT, rel)); start = max(j for j in range(i) if FN.match(L[j - 1]) if j >= 1)
    body = L[start - 1:i]
    gidx = [k for k, l in enumerate(body) if 'if(!gContactBarrierMechanism)' in l.replace(' ', '')]
    b_ok = bool(gidx); gate_fn = fn
    print('  funkcja %s od linii %d; bramka w liniach %s' % (fn, start, [start + k for k in gidx]))
sets = [(i, l.strip()) for i, l in enumerate(lines(CI), 1) if re.search(r'gContactBarrierMechanism\s*=\s*true', l)]
c_ok = False
for i, l in sets:
    prev = lines(CI)[max(0, i - 8):i]
    hit = any('"--contact-barrier"' in x for x in prev)
    print('  przypisanie w linii %d: %s; galaz --contact-barrier w 8 liniach wyzej: %s' % (i, l, hit))
    c_ok = hit
c_ok = c_ok and len(sets) == 1
others = [(p, i) for p in [CA] for i, l in enumerate(lines(p), 1) if re.search(r'gContactBarrierMechanism\s*=\s*true', l)]
c_ok = c_ok and not others
print('V2: a %s, b %s, c %s ->' % (a_ok, b_ok, c_ok), 'TAK' if (a_ok and b_ok and c_ok) else 'NIE')

# ---- V3: comptonBarrierRadius in contact_annihilation.hpp
fn = 'plik'; uses = []
for i, l in enumerate(lines(CA), 1):
    m = FN.match(l)
    if m: fn = m.group(1)
    if 'comptonBarrierRadius' in l.split('//')[0]: uses.append((i, fn))
print('V3 uzycia:', uses)
ok3 = True
for i, f in uses:
    if f == 'estimateContactAnnihilation': continue
    if f == gate_fn:
        L = lines(CA); st = max(j for j in range(1, i) if FN.match(L[j - 1]))
        g = [j for j in range(st, i) if 'if(!gContactBarrierMechanism)' in L[j - 1].replace(' ', '')]
        print('  linia %d w %s: po bramce (linie %s)' % (i, f, g))
        if not g: ok3 = False
    else:
        print('  linia %d w %s: POZA' % (i, f)); ok3 = False
print('V3:', 'TAK' if (ok3 and uses) else 'NIE')
