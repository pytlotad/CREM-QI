# Audit 1149: P-state hyperfine of hydrogen from the proton spin phase in a two-spin Keppeler condition.
# Classical time average of r^-3 on the Kepler ellipse (numeric, checked against 1/(a^3 (1-e^2)^1.5)), N = L - S with S
# perpendicular to the orbit plane (|S| = 1/2), splitting = a <r^-3> |N|; QM: a <r^-3>_QM l(l+1)(j+1/2)/(j(j+1)).
import numpy as np
from scipy.integrate import quad
A2P12=59.1687139003   # MHz, engine (import 22), ana1046 / V43
def r3_time(n,L):
    a=n*n; e=np.sqrt(1-L*L/(n*n))
    # time average via eccentric anomaly E: r = a(1 - e cos E), dt ~ (1 - e cos E) dE
    num=quad(lambda E: (a*(1-e*np.cos(E)))**-3*(1-e*np.cos(E)),0,np.pi,epsabs=0,epsrel=1e-12)[0]
    return num/np.pi, 1/(a**3*(1-e*e)**1.5)
r3qm=1/24.
def qm(l,j): return r3qm*l*(l+1)*(j+0.5)/(j*(j+1))
scale=A2P12/qm(1,0.5)   # MHz per unit (a in atomic units)
out=[]
def P(s): print(s); out.append(s)
P('skala a = %.6f MHz (z 2P1/2 silnika %.7f MHz)'%(scale,A2P12))
rows=[('K','2P1/2',1.0,-0.5,1,0.5),('K','2P3/2',2.0,+0.5,1,1.5),('G','2P1/2',1.5,-0.5,1,0.5),('G','2P3/2',1.5,+0.5,1,1.5)]
res={}
for orb,name,L,S,l,j in rows:
    r3,r3a=r3_time(2,L); N=abs(L-S)   # S along +L (parallel) or -L (antiparallel): N = L - S_z
    cl=r3*N*scale; q=qm(l,j)*scale; R=cl/q; res[(orb,name)]=(cl,q,R)
    P('%s %s: L=%.1f S_z=%+.1f <r^-3> %.6f (wzor %.6f) |N| %.2f  klas. %.4f MHz  QM/silnik %.4f MHz  R %.4f'%(orb,name,L,S,r3,r3a,N,cl,q,R))
for name in ('2P1/2','2P3/2'):
    R=res[('K',name)][2]; P('%s K: |R-1| = %.4f -> %s'%({'2P1/2':'K1','2P3/2':'K2'}[name],abs(R-1),'TAK' if abs(R-1)<=0.05 else 'NIE'))
cl=res[('K','2P1/2')][0]; MHz2ueV=4.135667696e-3; c=299792458.0
P('K3 2P1/2 Keppeler: %.3f MHz = %.4f cm = %.5f ueV wobec Lundeen 1975 59,22(14) MHz: %+.3f MHz = %+.2f sigma'%(cl,c/(cl*1e6)*100,cl*MHz2ueV,cl-59.22,(cl-59.22)/0.14))
P('   kanaly: E(F=1) = +%.3f MHz, E(F=0) = -%.3f MHz (klas.); silnik +%.3f / -%.3f MHz'%(cl/4,3*cl/4,A2P12/4,3*A2P12/4))
c2=res[('K','2P3/2')][0]; q2=res[('K','2P3/2')][1]
P('   2P3/2 Keppeler: F=2 - F=1 %.3f MHz (E(F=2) +%.3f, E(F=1) -%.3f); QM %.3f MHz; pomiaru brak'%(c2,3*c2/8,5*c2/8,q2))
open('out1149.txt','w').write('\n'.join(out)+'\n')
