# Audit 1018: job lines "NAME|ENV|ARGS" for ../section-744/lock744.cpp (unchanged).  Stage G (+K) or stage C (argv: C kT GT).
import sys
TOR = {'t01': (0.5, 1.0), 't02': (0.5, 2.0), 't11': (1.5, 1.0)}
def steps(kT): return max(2000, int(round(20 * kT)))
def per(GT): return int(round(15 / float(GT)))
def line(name, kT, GT, jr, L, st, extra=''):
    return '%s|JR0=%s L0=%s GT=%s STEPS=%d%s|%d %s 0.5 1 0 0' % (name, jr, L, GT, st, extra, per(GT), kT)
if len(sys.argv) > 1 and sys.argv[1] == 'C':
    kT, GT = sys.argv[2], sys.argv[3]
    for t, (jr, L) in TOR.items():
        print(line('C1_k%s_g%s_%s' % (kT, GT, t), kT, GT, jr, L, 2 * steps(float(kT))))
        print(line('C2_k%s_g%s_%s' % (kT, GT, t), kT, GT, jr, L, steps(float(kT)), ' NRMAX=24 MMAX=12'))
else:
    print('K|JR0=0.5 L0=1.0 GT=0.1 STEPS=2000|100 10 0.5 1 0 0')
    for GT in ['0.01', '0.03', '0.1']:
        for kT in ['1000', '300', '100', '30', '10']:
            for t, (jr, L) in TOR.items():
                print(line('G_k%s_g%s_%s' % (kT, GT, t), kT, GT, jr, L, steps(float(kT))))
