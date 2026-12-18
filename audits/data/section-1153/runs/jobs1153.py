# Audit 1153: job list (argv[1] output dir with the 978 dumps).  Program ../local1153.cpp.  980 lines (4 channels) + SELFP=1, TEND 12000 / 20000;
# control C0 / C9: hydrogen F=0 with SELFP=0 TEND=1300 on local1153 (C0) and local979 (C9, prefix marks the binary).
import os, re, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); O = sys.argv[1]
J = [x.strip() for x in subprocess.run([sys.executable, os.path.join(D, '..', '..', 'section-980', 'runs', 'jobs980.py'), O], capture_output=True, text=True, check=True).stdout.split('\n') if x.strip()]
L = []
for x in J:
    tend = 12000 if '_F_H_' in x else 20000
    L.append('S' + re.sub(r' TEND=\S+', f' TEND={tend}', x)[1:] + ' SELFP=1')
c = re.sub(r' TEND=\S+', ' TEND=1300', J[0])
L.append('C0' + c[1:] + ' SELFP=0'); L.append('C9' + c[1:])
print('\n'.join(L))
