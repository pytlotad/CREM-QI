# Audit 1309 (before runs): the e+e- collision boundary in the s band and the share of the contact rule it takes.
# Periapsis r_p = r* at  b_c^2 = r*^2 + k r*/K  ->  L_c = p b_c ~ sqrt(2 mu k r*) = hbar sqrt(alpha g/4) (K-independent, r* << r_p).
# Contact exposure (1306): X ~ p [eta (pi + chi)/lam + 2], lam = L/hbar, chi = 2 asin(1/e), e = sqrt(1 + lam^2/eta^2).
# Plane wave: uniform in b^2 = uniform in lam^2 -> weight lam dlam; share f = int_0^lc X lam / int_0^1 X lam.
import math
alpha=7.2973525643e-3; g=2.00231930436; mec2=510998.95069; hbarc=197.3269804e-9  # eV m
rstar=193.30e-15
lc_exact=lambda K: math.sqrt(2*(mec2/2)*K)/hbarc*math.sqrt(rstar**2+alpha*hbarc*rstar/K)
print("L_c/hbar sqrt(alpha g/4) = %.6f" % math.sqrt(alpha*g/4))
for K in (0.5,1.0,5.0):
    v=math.sqrt(2*K/(mec2/2)); eta=alpha/v; lc=lc_exact(K)
    F=lambda lam: eta*(math.pi+2*math.asin(1/math.sqrt(1+lam*lam/eta/eta)))+2*lam
    N=200000; integ=lambda a,b: sum(F(a+(b-a)*(i+0.5)/N) for i in range(N))*(b-a)/N
    print("K=%.1f eV  eta=%.4f  L_c/hbar=%.6f  b_c=%.3f pm  share f=%.5f" % (K,eta,lc,lc/(math.sqrt(2*(mec2/2)*K)/hbarc)*1e12,integ(0,lc)/integ(0,1)))
