# Audit 966: rules H966r, g (pre-registered in prereg966.txt).  No runs: ana962 / 963 / 964 / 965 re-run on their archives.
import os, sys, subprocess, tarfile, tempfile
D = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(D, '..')
X = os.environ.get('X966') or tempfile.mkdtemp(prefix='x966_'); out = {}; ok = {}
for s in ('962', '963', '964', '965'):
    env = dict(os.environ, LC_ALL='C')
    if s != '963':
        d = os.path.join(X, s); os.makedirs(d, exist_ok=True)
        with tarfile.open(os.path.join(B, f'section-{s}', 'runs', f'runs{s}.tar.xz')) as tf: tf.extractall(d, filter='data')
        env['ANA_O'] = os.path.join(d, 'runs')
    r = subprocess.run([sys.executable, os.path.join(B, f'section-{s}', f'ana{s}.py')], env=env, capture_output=True)
    out[s] = r.stdout.decode(); ok[s] = r.returncode == 0 and r.stdout == open(os.path.join(B, f'section-{s}', 'out', f'ana{s}.txt'), 'rb').read()
print("=== H966r: ana962 / 963 / 964 / 965 na archiwach = out/ana96x.txt bajtowo ===")
for s in out: print(f"  ana{s}: {'IDENT' if ok[s] else 'ROZNE'} ({len(out[s])} B)")
print(f"H966r: {'TAK' if all(ok.values()) else 'NIE'} ({sum(ok.values())} / 4)")
def line(s, key):
    ls = [l for l in out[s].splitlines() if l.startswith(key)]; return ls[-1].strip() if ls else 'brak'
print("=== H966g (GLOWNA G, bramka L6) ===")
L = {k: line(s, k) for s, k in (('962', 'H962g'), ('963', 'H963L'), ('964', 'H964n'), ('965', 'H965n'))}
for v in L.values(): print(f"  {v}")
okg = all(L[k].endswith('TAK') for k in ('H962g', 'H964n', 'H965n'))
print(f"H966g (GLOWNA G): {'TAK' if okg else 'NIE'}")
