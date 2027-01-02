# Audit 1446: 12 dynamic runs of the 1231 Ps line chain, RR 2 base (as 1419: LL=0 SRET=0 SAVG=0 RR=2 RRP=1, XRET 1 kept), local1419.
# Mode K: the same 12 lines untransformed, TEND 300, on local1419 and on the original binary (K1 byte check).
import sys, subprocess, os
D = os.path.dirname(os.path.abspath(__file__)); A = os.path.join(D, '..', '..')
SRC = {'1204': (('ZP_k2', 'ZP_k4'), 'local1159'), '1207': (('S1_ZP_k4', 'S1_ZP_k8'), 'local1159'),
       '1215': (('B_k2', 'O_k2', 'O_k4', 'Pp_k2'), 'local1215'), '1217': (('B1_k4', 'O1_k4', 'O1_k8', 'P1_k4'), 'local1215')}
mode = sys.argv[1] if len(sys.argv) > 1 else 'P'
J = []
for s, (names, orig) in SRC.items():
    out = subprocess.run([sys.executable, '-B', os.path.join(A, f'section-{s}', 'runs', f'jobs{s}.py')], capture_output=True, text=True, check=True).stdout
    L = {l.split(' ', 1)[0]: l.split(' ', 1)[1] for l in out.splitlines() if l.strip()}
    for n in names:
        line = L[n]
        if mode == 'P':
            for a, b in ((' LL=1 ', ' LL=0 '), (' SRET=1 ', ' SRET=0 '), (' SAVG=1 ', ' SAVG=0 '), (' RR=0 ', ' RR=2 ')):
                assert line.count(a) == 1, (a, n); line = line.replace(a, b)
            J.append(f'{s}_{n} local1419 {line} RRP=1')
        else:
            short = line + ' TEND=300'
            J.append(f'K_{s}_{n} local1419 {short}'); J.append(f'Kref_{s}_{n} {orig} {short}')
assert len(J) == (12 if mode == 'P' else 24)
for l in J: print(l)
