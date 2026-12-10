# Audit 958: rules H958r, g (pre-registered in prereg958.txt).  No runs: ana956 / ana957 re-run on their archives (scratchpad x958).
import os, sys, subprocess, tarfile, tempfile
D = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(D, '..')
X = os.environ.get('X958') or tempfile.mkdtemp(prefix='x958_')
out = {}
for s in ('956', '957'):
    d = os.path.join(X, s); os.makedirs(d, exist_ok=True)
    with tarfile.open(os.path.join(B, f'section-{s}', 'runs', f'runs{s}.tar.xz')) as tf: tf.extractall(d, filter='data')
    env = dict(os.environ, ANA_O=os.path.join(d, 'runs'), LC_ALL='C')
    r = subprocess.run([sys.executable, os.path.join(B, f'section-{s}', f'ana{s}.py')], env=env, capture_output=True)
    out[s] = r.stdout; ref = open(os.path.join(B, f'section-{s}', 'out', f'ana{s}.txt'), 'rb').read()
    out[s + 'ok'] = r.returncode == 0 and r.stdout == ref
print("=== H958r: ana956 / ana957 na archiwach = out/ana956.txt / out/ana957.txt bajtowo ===")
for s in ('956', '957'): print(f"  ana{s}: {'IDENT' if out[s + 'ok'] else 'ROZNE'} ({len(out[s])} B)")
okr = out['956ok'] and out['957ok']; print(f"H958r: {'TAK' if okr else 'NIE'}")
def line(s, key):
    ls = [l for l in out[s].decode().splitlines() if l.startswith(key)]; return ls[-1] if ls else 'brak'
print("=== H958g (GLOWNA G, bramka L4): H956s TAK i H957p TAK w odtworzonych wynikach ===")
for s, k in (('956', 'H956s'), ('957', 'H957p'), ('957', 'H957r')): print(f"  {line(s, k)}")
okg = line('956', 'H956s').rstrip().endswith('TAK') and line('957', 'H957p').rstrip().endswith('TAK')
print(f"H958g (GLOWNA G): {'TAK' if okg else 'NIE'}")
print("=== RAPORT: linie Delta z odtworzonych wynikow ===")
for s in ('956', '957'):
    for l in out[s].decode().splitlines():
        if 'Delta(2P3/2' in l or l.strip().startswith('srednia') or 'Delta_F1 - Delta_F0' in l or l.strip().startswith('o-Ps: Delta'): print(f"  {s}: {l.strip()}")
