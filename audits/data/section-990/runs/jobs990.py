# Audit 990: job list (argv[1] output dir).  Program ../section-984/local984.cpp unchanged.  2p and 2s copies (no seed: TSEED 1e9), TEND 8000, RADOUTS 4000, 8000;
# construction A (981 phase-2 lines without RADANG: RADW 1, RADWC = W, RADSUB 2) and B' (+ RADANG 1 + RADRAD 1); 4 channels.
import os, re, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); O = sys.argv[1]
J = [x.strip() for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-981', 'runs', 'jobs981.py'), '2', '/nonexistent'], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
def sub(x, kv):
    for k, v in kv.items(): x = re.sub(rf'(?<= ){k}=\S+', f'{k}={v}', x)
    return x
L = []
for x in J:
    assert ' RADANG=1' in x; base = sub(x.replace(' RADANG=1', ''), {'TSEED': '1e9', 'TEND': 8000})
    base = re.sub(r' RADINS=\S+', '', base); base = re.sub(r' RADIN=\S+', '', base)
    for tag, ex in (('CA', ''), ('CB', ' RADANG=1 RADRAD=1')):
        nm = tag + base.split()[0][1:]; L.append(nm + ' ' + ' '.join(base.split()[1:]) + ex + f' RADOUT={O}/{nm} RADOUTS=4000,8000')
print('\n'.join(L))
