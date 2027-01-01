# Audit 1427: P (survey, TEND 1), B (bytes local1427 vs local1426), N (rejections) -- see prereg1427.txt.  Line format: name binary KEY=VAL ...
import os, subprocess, sys
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../..')
def run(n, *a): return subprocess.run([sys.executable, '-B', f'{B}/section-{n}/runs/jobs{n}.py', *a], capture_output=True, text=True, check=True).stdout.splitlines()
def kv(l): return [x for x in l.split()[1:] if '=' in x]                      # drops the binary token of jobs1424 lines
def setk(toks, **ch):
    d = {}; [d.__setitem__(x.split('=', 1)[0], x.split('=', 1)[1]) for x in toks]
    for k, v in ch.items():
        if v is None: d.pop(k, None)
        else: d[k] = v
    return ' '.join(f'{k}={v}' for k, v in d.items())
L = {}
for l in run('1325', 'A', 'X'): L['1325' + l.split()[0]] = [x for x in kv(l) if not x.startswith('DUMPF=')]
for l in run('1325', 'B', 'X'):
    if l.startswith('R_'): L['1325' + l.split()[0]] = kv(l)
for n in ('1335', '1355', '1356', '1424'):
    for l in run(n): L[n + l.split()[0]] = kv(l)
for k, t in L.items(): print(f'P_{k} local1427 {setk(t, TEND="1")}')
BL = {'R_Ps_o': '1325R_Ps_o', 'R_Ps_p': '1325R_Ps_p', 'H_F0': '1424S_F0', 'H_F1': '1424S_F1', 'Mu_F0': '1355S_Mu_F0', 'Mu_F1': '1355S_Mu_F1', 'TM_o': '1356TM_o', 'TM_p': '1356TM_p'}
for c, k in BL.items():
    te = '100' if k.startswith('1356') else '2000'
    for b in ('local1427', 'local1426'): print(f'B{b[-2:]}_{c} {b} {setk(L[k], TEND=te, SPSH=None, HFCS=None)}')
H = L['1424S_F0']; PS = L['1325R_Ps_o']
print(f'N1 local1427 {setk(H, SPHI="0", AEPSI="0", ANN="1", SPSH=None, HFCS=None, TEND="1")}')
print(f'N2 local1427 {setk(PS, G1="5.5856946893", TEND="1")}')
print(f'N3 local1427 {setk(PS, SPHI="1", AEPSI="2", SOQ=None, SSD=None, DARW=None, DSEL=None, HFC=None, ANN=None, SPS=None, TEND="1")}')
print(f'N4 local1427 {setk(H, M1="0.5", SPSH=None, HFCS=None, TEND="1")}')
print(f'N5 local1427 {setk(H, SPS="1", SPSH=None, HFCS=None, TEND="1")}')
print(f'N6 local1427 {setk(H, HFC="1", SPSH=None, HFCS=None, TEND="1")}')
