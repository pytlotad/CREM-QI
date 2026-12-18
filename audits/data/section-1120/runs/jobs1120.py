# Audit 1120: 6 runs of local1107 (unchanged): jobs C200 of 1119 (2P1/2, SRET 0, psi 2.25 U* = 4.0045e-7 Ha) at W = 0.125 / 0.25 / 0.5, with
# U0_chi = 2 N_def / Cap_pred(W), Cap_pred = 0.0337 (W / 0.25) (prediction Cap ~ W; 0.0337 measured in 1119 at W 0.25), N_def = 1.459e-7; TEND 50 000.
import os, subprocess, sys
D = os.path.dirname(os.path.abspath(__file__)); o = subprocess.run([sys.executable, '-B', os.path.join(D, '..', '..', 'section-1119', 'runs', 'jobs1119.py')], capture_output=True, text=True, check=True).stdout.splitlines()
for l in o:
    if not l.startswith('C200'): continue
    for tag, w in (('W0125', .125), ('W0250', .25), ('W0500', .5)):
        u = 2 * 1.459e-7 / (0.0337 * w / .25); s = l.replace('KAPR=-9.140000e-06', f'KAPR={-u:.6e}').replace(' W=0.25 ', f' W={w} ')
        assert f'KAPR={-u:.6e}' in s and f' W={w} ' in s; print(tag + s[4:])
