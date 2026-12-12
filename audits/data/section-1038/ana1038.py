# Audit 1038: dynamical mass vs the 993 hidden momentum; comparison at fixed p (Dirac, fixed n) vs fixed v.  m = c = hbar = q = 1,
# B along z, x = q B hbar/(m^2 c^2); moment || B <-> s_z > 0 (q > 0, g = 2).  C = [(omega_par - omega_anti)/omega_0]/x.
from mpmath import mp, mpf, sqrt, findroot, matrix, nstr
mp.dps = 50
x = mpf('1e-9'); half = mpf(1)/2
def cross(a, b): return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
def dot(a, b): return sum(ai*bi for ai, bi in zip(a, b))
def sc(k, a): return [k*ai for ai in a]
def add(a, b): return [ai+bi for ai, bi in zip(a, b)]
B = [0, 0, x]                      # q B = x
def K993(beta, s):                 # |p|/|v| from the 993 vector formula, v along x, proper spin s along z
    v = [beta, 0, 0]; g = 1/sqrt(1-beta**2); S = [0, 0, s]
    Sig = add(sc(g, S), sc(-g*g/(g+1)*dot(v, S), v))
    F = cross(v, B)
    ph = sc(g, add(cross(F, Sig), sc(dot(F, v), cross(Sig, v))))
    p = add(sc(g, v), ph)
    return p[0]/beta, Sig[2]
def Kdyn(beta, s):                 # gamma (m - q s.B'/(m c^2)), B' rest-frame field
    v = [beta, 0, 0]; g = 1/sqrt(1-beta**2)
    Bp = add(sc(g, B), sc(-g*g/(g+1)*dot(v, B), v))
    return g*(1 - s*Bp[2])
def Kextra(beta, s):               # (f): 993 plus an extra dynamical mass m - mu.B'/c^2
    g = 1/sqrt(1-beta**2)
    return K993(beta, s)[0] - g*g*s*x
def omega(K): return x/K
def beta_at_p(p, Kfun, spin, lab):
    def f(b):
        s = spin*sqrt(1-b**2) if lab else spin      # lab Sigma = gamma s fixed
        return Kfun(b, s)*b - p
    b0 = p/sqrt(1+p*p)
    return findroot(f, b0)
def C_fixed_v(beta, Kfun, lab):
    g = 1/sqrt(1-beta**2)
    s = (lambda S: S/g) if lab else (lambda S: S)
    return (omega(Kfun(beta, s(half))) - omega(Kfun(beta, s(-half))))/(x/g)/x
def C_fixed_p(beta, Kfun, lab):
    g = 1/sqrt(1-beta**2); p = g*beta
    w = []
    for S in (half, -half):
        b = beta_at_p(p, Kfun, S, lab); gb = 1/sqrt(1-b**2)
        w.append(omega(Kfun(b, S/gb if lab else S)))
    return (w[0]-w[1])/(x/g)/x
def C_dirac(beta):
    g2 = 1/(1-beta**2); n = (g2-1)/(2*x) - 1
    E = lambda nn, par: sqrt(1 + 2*x*(nn+half) + (-x if par else x))
    fp, fa = E(n+1, True)-E(n, True), E(n+1, False)-E(n, False)
    return (fp-fa)/((fp+fa)/2)/x
K993v = lambda b, s: K993(b, s)[0]
print("x =", nstr(x, 3), " g = 2")
for beta in (mpf('0.01'), mpf('0.1'), mpf('0.5'), mpf('0.9')):
    g = 1/sqrt(1-beta**2)
    a = max(abs(K993v(beta, S)/Kdyn(beta, S) - 1) for S in (half, -half))
    cD = C_dirac(beta)
    cps, cpp = C_fixed_p(beta, K993v, True), C_fixed_p(beta, K993v, False)
    cvs, cvp = C_fixed_v(beta, K993v, True), C_fixed_v(beta, K993v, False)
    cf = C_fixed_p(beta, Kextra, True)
    print(f"v/c {nstr(beta,3):>5} gamma {nstr(g,10)} 1/gamma^2 {nstr(1/g**2,10)}")
    print(f"   (a) max|K993/Kdyn - 1| {nstr(a,3)}   Sigma_z/s {nstr(K993(beta, half)[1]/half,10)}")
    print(f"   (e) Dirac C_D {nstr(cD,12)}")
    print(f"   (b) staly p, Sigma: C {nstr(cps,12)}  C/C_D - 1 {nstr(cps/cD-1,3)}")
    print(f"   (c) staly p, s:     C {nstr(cpp,12)}  (1/gamma {nstr(1/g,10)})")
    print(f"   (d) staly v, Sigma: C {nstr(cvs,12)};  staly v, s: C {nstr(cvp,12)} (gamma {nstr(g,10)})")
    print(f"   (f) 993 + dodatkowa masa dynamiczna, staly p, Sigma: C {nstr(cf,12)}  C/C_D - 1 {nstr(cf/cD-1,6)}")
