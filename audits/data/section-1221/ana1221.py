# Audit 1221: capture of whole-orbit mode field + gauge source + postac P force (lock1221.cpp FP 1).  Rules in prereg1221.txt.
import os, glob, filecmp, subprocess
D = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(t): OUT.append(t); print(t)
TOR = {'t01': (0.5, 1.0), 't02': (0.5, 2.0), 't11': (1.5, 1.0)}
def rd(f):
    r = [l.split() for l in open(f) if l.strip() and not l.startswith('#')]
    return [(int(a[0]), float(a[2]), float(a[3])) for a in r], any('unbound' in l for l in open(f))
# control
tmp = '/tmp/claude-1000/s/069245006898/scratchpad/s1221/arch'; os.makedirs(tmp, exist_ok=True)
subprocess.run(['tar', 'xJf', os.path.join(D, '..', 'section-1180', 'runs', 'runs1180.tar.xz'), '-C', tmp, 'runs/K_k30_g0.01_t11.txt'], check=True)
k_ok = filecmp.cmp(os.path.join(D, 'out', 'runs_e1e-3', 'K_k30_g0.01_t11.txt'), os.path.join(tmp, 'runs', 'K_k30_g0.01_t11.txt'), shallow=False)
P(f"H1221k (FP 0 = lock1180 K bajt w bajt): {'TAK' if k_ok else 'NIE'}")
sel = False; nplat = 0
for eps in ('1e-3', '1e-4'):
    for chi in ('c0', 'cpi'):
        cap = 0; tot = 0
        for t, (j0, l0) in TOR.items():
            for dn in ('e', 'p', 'm'):
                f = os.path.join(D, 'out', 'runs_e' + eps, 'P_%s_%s_%s.txt' % (t, chi, dn)); rows, unb = rd(f); last = rows[-50:]
                mj = sum(r[1] for r in last) / len(last); ml = sum(r[2] for r in last) / len(last)
                rj = max(r[1] for r in last) - min(r[1] for r in last); rl = max(r[2] for r in last) - min(r[2] for r in last)
                plat = rj <= 0.02 and rl <= 0.02 and not unb; c = plat and abs(mj - j0) <= 0.05 and abs(ml - l0) <= 0.05
                nplat += plat
                if dn != 'e': tot += 1; cap += c
                P(f'  eps {eps} {chi} {t} start {dn}: okresy {rows[-1][0]}{" UNBOUND" if unb else ""}; ostatnie 50: J_r {mj:.4f} (zakres {rj:.4f}), L {ml:.4f} (zakres {rl:.4f}); '
                  f'plateau {"tak" if plat else "nie"}; w EBK +-0,05 {"tak" if c else "nie"}; J_r - EBK {mj - j0:+.4f}, L - m {ml - l0:+.4f}')
        P(f' eps {eps} {chi}: wychwyt startow +-0,15 do EBK {cap}/{tot}'); sel |= cap >= 5
P(f"H1221w (wybor EBK: >= 5/6 startow +-0,15 wychwyconych przy jakims eps, chi): {'TAK' if sel else 'NIE'}")
P(f'H1221a (raport): plateau gdziekolwiek {nplat}/36')
P('kanaly: ruch wzgledny bez spinu -- wodor F = 0 / F = 1 i p-Ps / o-Ps jednakowo z konstrukcji')
open(os.path.join(D, 'out', 'ana1221.txt'), 'w').write('\n'.join(OUT) + '\n')
