# Audit 1146: Breit factor of nS1/2 hyperfine -- Dirac reference (numeric) vs classical
# relativistic Coulomb orbits (candidates A, B, C of prereg1146).  Units m = c = hbar = 1, k = x = Z alpha.
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
ALPHA=1/137.035999177   # engine alpha (physical_constants.hpp, audit 724)
# ---------------- Dirac ----------------
def dirac_I(n,x):
    kap=-1; g=np.sqrt(1-x*x); nr=n-1
    E=1/np.sqrt(1+(x/(nr+g))**2); lam=np.sqrt(1-E*E)
    def rhs_r(r,y):
        G,F=y[0],y[1]
        return [-kap*G/r+(E+1+x/r)*F, kap*F/r-(E-1+x/r)*G, G*G+F*F, G*F/r**2]
    def rhs_t(t,y):
        r=np.exp(t); d=rhs_r(r,y); return [r*v for v in d]
    r0=1e-6/x; b=(g+kap)/x   # F/G at origin: g a = -kap a + x b
    a0=r0**g; G0,F0=a0,b*a0
    N0=(1+b*b)*r0**(2*g+1)/(2*g+1); H0=b*r0**(2*g-1)/(2*g-1)
    rm=(n*n)/x*0.8; rmax=(60+10*n)/lam*0+ 40/lam
    so=solve_ivp(rhs_t,[np.log(r0),np.log(rm)],[G0,F0,N0,H0],method='DOP853',rtol=1e-13,atol=1e-300)
    Go,Fo,No,Ho=so.y[:,-1]
    s=-np.sqrt((1-E)/(1+E))
    G1=np.exp(-lam*rmax); si=solve_ivp(rhs_r,[rmax,rm],[G1,s*G1,0,0],method='DOP853',rtol=1e-13,atol=1e-300)
    Gi,Fi,Ni,Hi=si.y[:,-1]
    c=Go/Gi; mis=(c*Fi-Fo)/Fo
    Ntot=No-c*c*Ni; Htot=Ho-c*c*Hi
    return Htot/Ntot, mis
def fit0(fun,xs):
    ys=np.array([fun(x) for x in xs]); X=np.vander(np.array(xs)**2,3,increasing=True)
    co=np.linalg.lstsq(X,ys,rcond=None)[0]; return co
xs=[0.002,0.003,0.004,0.006,0.008,0.01]
out=[]
def P(s): print(s); out.append(s)
L={}; mism=0
for n in (1,2):
    co=fit0(lambda x: dirac_I(n,x)[0]/x**3, xs); L[n]=co[0]
    for x in xs+[ALPHA,0.3]: mism=max(mism,abs(dirac_I(n,x)[1]))
P('R1  Dirac: max niedopasowanie F w punkcie zszycia %.1e'%mism)
P('    lim I(2S)/I(1S) = %.10f (oczekiwane 0,125)'%(L[2]/L[1]))
fD={}; cD={}
for n in (1,2):
    fD[n]=lambda x,n=n: dirac_I(n,x)[0]/x**3/L[n]
    co=fit0(lambda x:fD[n](x)-1, xs); cD[n]=co[1]
eides=lambda x: 1/(np.sqrt(1-x*x)*(2*np.sqrt(1-x*x)-1))
for x in (ALPHA,0.1,0.3):
    P('    1S x=%.6f: Dirac %.12f  Eides Tab.XII %.12f  wzgl. %.1e'%(x,fD[1](x),eides(x),fD[1](x)/eides(x)-1))
P('    c_1 Dirac %.6f (Tab.XII 1,5), c_2 Dirac %.6f'%(cD[1],cD[2]))
# ---------------- classical relativistic orbit ----------------
def orbit(Lq,N,x):
    def act(E):
        A=1-E*E; S=np.sqrt(max((E*x)**2+A*(x*x-Lq*Lq),0)); r1=(E*x-S)/A; r2=(E*x+S)/A
        cc,d=(r1+r2)/2,(r2-r1)/2
        return 2*quad(lambda t: np.sqrt(A)*d*d*np.sin(t)**2/(cc-d*np.cos(t)),0,np.pi,epsabs=0,epsrel=1e-13,limit=200)[0],cc,d,A
    Esom=1/np.sqrt(1+(x/(N+np.sqrt(Lq*Lq-x*x)))**2)
    if N==0: E=Esom
    else:
        Elo=1/np.sqrt(1+(x/(N+np.sqrt(Lq*Lq-x*x)))**2*1.5); Ehi=min(1-1e-16, 1/np.sqrt(1+(x/(N+np.sqrt(Lq*Lq-x*x)))**2/1.5))
        E=brentq(lambda E: act(E)[0]-2*np.pi*N, Elo, Ehi, xtol=1e-17, rtol=1e-15)
    _,cc,d,A=act(E)
    def tav(f):
        w=lambda t: (E+x/(cc-d*np.cos(t)))*(cc-d*np.cos(t))
        num=quad(lambda t: f(cc-d*np.cos(t))*w(t),0,np.pi,epsabs=0,epsrel=1e-13,limit=200)[0]
        den=quad(w,0,np.pi,epsabs=0,epsrel=1e-13,limit=200)[0]
        return num/den
    return E,Esom,tav
def cand(kind,n,x):
    if kind in 'AB': Lq,N=1.0,n-1
    else: Lq,N=0.5,n-1+0.5
    E,Esom,tav=orbit(Lq,N,x)
    ref=x**3/(n**3*Lq)
    if kind=='B': v=tav(lambda r: E+x/r)*tav(lambda r: x/r**2)
    else: v=tav(lambda r:(E+x/r)*x/r**2)
    return v/ref,E,Esom
P('R2  orbity klasyczne (energia z dzialania vs wzor Sommerfelda -- kontrola):')
for k in 'AC':
    for n in (1,2):
        f,E,Es=cand(k,n,0.05); P('    %s n=%d x=0,05: E %.15f  Sommerfeld %.15f'%(k,n,E,Es))
res={}
for k in 'ABC':
    for n in (1,2):
        co=fit0(lambda x: cand(k,n,x)[0]-1, xs); c=co[1]
        fa=cand(k,n,ALPHA)[0]
        res[(k,n)]=(c,fa)
        P('    %s %dS: c = %.6f (Dirac %.6f, wzgl. %+.2e)  f(alpha)-1 = %.4f ppm (Dirac %.4f ppm)'%(k,n,c,cD[n],c/cD[n]-1,(fa-1)*1e6,(fD[n](ALPHA)-1)*1e6))
for k in 'ABC':
    ok=all(abs(res[(k,n)][0]/cD[n]-1)<0.01 for n in (1,2))
    P('    kandydat %s: %s'%(k,'TAK' if ok else 'NIE'))
# ---------------- R3 ----------------
EF=1418840.11  # kHz, Eides (407)
b1=(fD[1](ALPHA)-1); b2=(fD[2](ALPHA)-1)
P('R3  Breit 1S %+.3f kHz (%+.3f ppm), 2S (x8) %+.3f kHz (%+.3f ppm)'%(EF*b1,b1*1e6,EF*b2,b2*1e6))
P('    czesc Breita w D21 = E_F (f2 - f1) = %+.3f kHz wobec D21 z pomiarow 48,923 kHz'%(EF*(b2-b1)))
P('    1S: silnik +79,75 kHz; z Breitem %+.2f kHz (dopiero radiacyjne a(Za) -96,22 ppm sprowadzaja w dol)'%(79.75+EF*b1))
open('out1146.txt','w').write('\n'.join(out)+'\n')
