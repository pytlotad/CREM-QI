# Audit 1059 POST HOC diagnostic: held() criteria per run (Lk/Li, dL, dr) -> out/held1059.txt.
import os, sys
D = os.path.dirname(os.path.abspath(__file__)); sys.argv = ['x']
src = open(os.path.join(D, 'ana1059.py')).read(); src = src[:src.index("S = {('Z', 0)")]
__file__ = os.path.join(D, 'ana1059.py'); exec(src)
for arm, ch in (('Z', 'Z'), ('H5', 'F0'), ('H3', 'F0'), ('H5', 'F1'), ('H3', 'F1')):
    for kt, v in KT:
        r = meas(kt, raw(arm, nm35(ch, kt)).decode().splitlines(), 3, 2.5, v)
        print(f"{arm} {ch} {kt}: ncyc {r['ncyc']} Lk/Li-1 {r['Lk']/r['Li']-1:+.2e} dL {r['dL']:+.2e} dr {r['dr']:+.2e} Jt-3 {r['Jt']-3:+.3e} Ek {r['Ek']:+.10e}")
