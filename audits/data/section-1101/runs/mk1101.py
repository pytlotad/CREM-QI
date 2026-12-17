# Audit 1101: mem1101.cpp = mem1100.cpp (../../section-1100/runs/mkmem.py) with RK step 0.00125 and orbit tolerance 1e-13.   python3 -B mk1101.py OUT.cpp
import os, sys, subprocess
D = os.path.dirname(os.path.abspath(__file__)); subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1100', 'runs', 'mkmem.py'), sys.argv[1]], check=True); s = open(sys.argv[1]).read()
for a, b in (('const double h = 0.0025;', 'const double h = 0.00125;'), ('< 1e-11) break;', '< 1e-13) break;')): assert s.count(a) == 1; s = s.replace(a, b)
open(sys.argv[1], 'w').write(s)
