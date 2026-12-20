# Audit 1180: job lines "NAME|ENV|ARGS" for ../lock1180.cpp; torus set, steps and periods exactly as jobs1018.py.
TOR = {'t01': (0.5, 1.0), 't02': (0.5, 2.0), 't11': (1.5, 1.0)}
def steps(kT): return max(2000, int(round(20 * kT)))
def per(GT): return int(round(15 / float(GT)))
def line(name, kT, GT, jr, L, br):
    return '%s|JR0=%s L0=%s GT=%s STEPS=%d BRANCH=%d|%d %s 0.5 1 0 0' % (name, jr, L, GT, steps(float(kT)), br, per(GT), kT)
print(line('K_k30_g0.01_t11', '30', '0.01', 1.5, 1.0, 0))          # control: = archive 1018 G_k30_g0.01_t11 byte for byte
for GT in ['0.003', '0.01']:
    for kT in ['100', '30', '10']:
        for t, (jr, L) in TOR.items():
            print(line('B_k%s_g%s_%s' % (kT, GT, t), kT, GT, jr, L, 1))
for t, (jr, L) in TOR.items():                                       # reference: full reading at the new Gamma
    print(line('F_k30_g0.003_%s' % t, '30', '0.003', jr, L, 0))
