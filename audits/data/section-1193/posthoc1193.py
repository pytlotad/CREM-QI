# Audit 1193 POST HOC (author's remark: smear the contact term with W = a0/(2 mu)); python3 -B posthoc1193.py
import mpmath as mp
mp.mp.dps=20
def orbit_avg(f, mu, n, L):
    # Kepler relative orbit, k=1: a = n^2/mu, e = sqrt(1-L^2/n^2); time average via eccentric anomaly: dt ~ (1 - e cos E) dE
    a=n**2/mu; e=mp.sqrt(1-(L/n)**2)
    return mp.quad(lambda E: f(a*(1-e*mp.cos(E)))*(1-e*mp.cos(E)), [0,mp.pi])/mp.pi, a*(1-e)
for name,mu in (('Ps',mp.mpf(1)/2),('H',mp.mpf(1836.15267343)/1837.15267343)):
    W=1/(2*mu); psi0=mu**3/mp.pi
    g=lambda r: (2*mp.pi*W**2)**-1.5*mp.e**(-r**2/(2*W**2))
    for L in (mp.mpf(1)/2, 1):
        av,rp=orbit_avg(g,mu,1,L)
        # force of smeared contact relative to dipole-dipole force at r: (8pi/3) (r/W^2) g(r) vs 3/r^4 (per unit mu1 mu2)
        print(name,'L',L,'r_p',mp.nstr(rp,4),'<g_W>/|psi(0)|^2',mp.nstr(av/psi0,6))
    r0=1/mu  # circular L=1
    print(name,'circular r',mp.nstr(r0,4),' contact force/dipole force at r0:',mp.nstr((8*mp.pi/3)*(r0/W**2)*g(r0)/(3/r0**4),5))
