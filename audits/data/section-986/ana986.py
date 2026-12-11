# Audit 986: L7 closure -- rules H986r, g (pre-registered in prereg986.txt).  Written after the prereg.  Unpacks the archives and reruns the analyses.
import os, sys, subprocess, tarfile, filecmp, shutil
D = os.path.dirname(os.path.abspath(__file__)); X = sys.argv[1] if len(sys.argv) > 1 else os.path.join(D, 'x986')
NN = ['973', '975', '979', '980', '983', '985']
VER = {'973': ['H973x'], '975': ['H975c', 'H975z'], '979': ['H979t'], '980': ['H980l', 'H980a'], '983': ['H983v'], '985': ['H985m']}
okr = {}; lines = {}
for nn in NN:
    sd = os.path.join(D, '..', f'section-{nn}'); xd = os.path.join(X, nn); os.makedirs(xd, exist_ok=True)
    with tarfile.open(os.path.join(sd, 'runs', f'runs{nn}.tar.xz')) as t: t.extractall(xd)
    out = subprocess.run([sys.executable, os.path.join(sd, f'ana{nn}.py')], capture_output=True, text=True, env={**os.environ, 'ANA_O': os.path.join(xd, 'runs')}).stdout
    ref = open(os.path.join(sd, 'out', f'ana{nn}.txt')).read(); okr[nn] = (out == ref)
    lines[nn] = [l for l in out.split('\n') if any(l.startswith(v) for v in VER[nn])]
    print(f"  ana{nn}: {len(out)} B, {'IDENTYCZNE' if okr[nn] else 'ROZNE'} z out/ana{nn}.txt")
    shutil.rmtree(xd)
print(f"H986r: {sum(okr.values())} / {len(NN)} bajtowo -> {'TAK' if all(okr.values()) else 'NIE'}")
print("=== H986g (GLOWNA G): linie werdyktow z odtworzonych analiz ===")
for nn in NN:
    for l in lines[nn]: print(f"  [{nn}] {l}")
need = {'973': 'H973x (GLOWNA X): ', '979': 'H979t (GLOWNA T): ', '985': 'H985m: ', '983': 'H983v: ', '975': 'H975c: '}
okg = {nn: any(l.startswith(p) and l.rstrip().endswith('TAK') for l in lines[nn]) for nn, p in need.items()}
print("H986g (GLOWNA G): " + ', '.join(f"{need[n].split()[0]} {'T' if v else 'N'}" for n, v in okg.items()) + f" -> {'TAK' if all(okg.values()) else 'NIE'}")
