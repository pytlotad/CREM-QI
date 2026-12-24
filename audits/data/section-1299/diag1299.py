# Po fakcie (nie werdykt): zaleznosc dI/I od T i od gladkiego wlaczenia petli (s(t) z ds/dt = 0 na koncach).
import sys, numpy as np
sys.argv=['x']; src=open('ana1299.py').read().replace('\nmain()\n','\n'); exec(src)
from scipy.integrate import solve_ivp
def run(I0, th0, T, smooth):
    def sf(t): u=t/T; return 2*np.pi*(u - np.sin(2*np.pi*u)/(2*np.pi)) if smooth else 2*np.pi*u
    def f(t, y):
        X, Y, Z = par(sf(t)); q, p, ph = y
        return [Y*q + Z*p, -(X*q + Y*p), np.sqrt(X*Z - Y*Y)]
    q0, p0 = from_angle_action(th0, I0, 0.0)
    nst=int(40*T)+1000; ts=np.linspace(0,T,nst)
    sol = solve_ivp(f, (0, T), [q0, p0, 0.0], t_eval=ts, rtol=1e-11, atol=1e-13, method='DOP853')
    th = np.unwrap(np.array([angle_action(sol.y[0][k], sol.y[1][k], sf(ts[k]))[0] for k in range(nst)]))
    return th[-1]-th[0]-sol.y[2][-1], angle_action(sol.y[0][-1], sol.y[1][-1], 2*np.pi)[1]/I0-1
for smooth in (False, True):
    for T in (50.0, 100.0, 200.0, 400.0, 800.0):
        d=[]; dI=[]
        for j in range(8):
            a,b=run(1.37, 2*np.pi*j/8, T, smooth); d.append(a); dI.append(b)
        d=np.array(d); m=np.angle(np.mean(np.exp(1j*d)))
        print("%s T %5.0f: dth_H %+.6f (rozrzut %.1e), max|dI/I| %.2e" % ("gladka" if smooth else "liniowa", T, m, np.max(np.abs(d-m)), np.max(np.abs(dI))))
