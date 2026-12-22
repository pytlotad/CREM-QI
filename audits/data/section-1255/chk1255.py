# Audit 1255: rule XRET = SRET; classify every run line of runs/jobs*.py in sections 1159-1254.  python3 -B chk1255.py
import os, re, glob, subprocess, sys, collections
H0 = os.path.dirname(os.path.abspath(__file__)); A = os.path.dirname(H0); R = os.path.dirname(os.path.dirname(A)); OUT = []
def P(t): OUT.append(t); print(t, flush=True)
src = open(os.path.join(R, 'modules', 'crem_collapse.hpp')).read()
m = re.search(r'inline double larmorOrbitAveragedPower\(.*?\n}\n', src, re.S); hc = bool(m) and 'pairDipoleCharge' in m.group(0)
P(f"H1255c: larmorOrbitAveragedPower {'zawiera' if hc else 'NIE zawiera'} pairDipoleCharge")
def cls(l):
    v = {}
    for tok in l.split()[1:]:
        if '=' in tok: k, x = tok.split('=', 1); v[k] = x
    f = lambda k: float(v.get(k, '0') or 0) != 0
    ll, x, s = f('LL'), f('XRET'), f('SRET')
    if ll: c = 'Z' if (x and s) else 'F' if (not x and not s) else 'M1' if x else 'M2'
    else: c = 'Z' if x else 'M2'
    return c, v.get('MODE', '?')
T = {}; skip = []
for sec in sorted(glob.glob(os.path.join(A, 'section-1[12][0-9][0-9]'))):
    n = int(sec.rsplit('-', 1)[1])
    if not 1159 <= n <= 1254: continue
    for js in sorted(glob.glob(os.path.join(sec, 'runs', 'jobs*.py'))):
        try: r = subprocess.run([sys.executable, '-B', js], capture_output=True, text=True, timeout=60, cwd=os.path.dirname(js))
        except subprocess.TimeoutExpired: skip.append(f'{n} {os.path.basename(js)} (timeout)'); continue
        ls = [l for l in r.stdout.splitlines() if l.strip() and '=' in l]
        if r.returncode or not ls: skip.append(f'{n} {os.path.basename(js)} (rc {r.returncode}, linii {len(ls)})'); continue
        for l in ls: T.setdefault(n, []).append((l.split()[0],) + cls(l))
for n in sorted(T):
    c = collections.Counter(x[1] for x in T[n]); P(f"{n}: " + ', '.join(f'{k} {c[k]}' for k in ('Z', 'F', 'M1', 'M2') if c[k]) + '  [' + ' '.join(f'{t}:{k}' for t, k, _ in T[n][:12]) + (' ...' if len(T[n]) > 12 else '') + ']')
P('pominiete generatory: ' + ('; '.join(skip) if skip else 'brak'))
lv = [(n, t, k) for n in T if 1241 <= n <= 1250 for t, k, _ in T[n]]
hz = bool(lv) and all(k == 'Z' for _, _, k in lv)
P(f"H1255z: biegi 1241-1250: {len(lv)}, poza Z: " + (', '.join(f'{n}:{t}:{k}' for n, t, k in lv if k != 'Z') or 'brak') + f" -> {'TAK' if hz else 'NIE'}")
def sret0(n): return [k for t, k, _ in T.get(n, []) if k in ('M1', 'F') or (k == 'Z') and False]
exp = {1186: 'M1', 1187: 'M1', 1254: 'M1', 1188: 'F'}; ok = True
for n, e in exp.items():
    ks = [k for t, k, _ in T.get(n, [])]; sel = [k for k in ks if k in ('M1', 'F')]; good = bool(sel) and all(k == e for k in sel); ok &= good
    P(f"  {n}: biegi bez zwrotu samoreakcji {sel} (oczekiwane {e}) {'TAK' if good else 'NIE'}")
P(f"H1255m: {'TAK' if ok else 'NIE'}"); P(f"H1255c: {'TAK' if hc else 'NIE'}")
open(os.path.join(H0, 'out', 'chk1255.txt'), 'w').write('\n'.join(OUT) + '\n')
