# Audit 1321 (code read + existing data, no runs): the impact parameter of default experiment 5.  Code (crem_interactions.cpp,
# energyScaledImpact): with stochastic reaction and forced capture (default) sigma_b = b_max(K)/2 per event,
# b_max^2 = r_K (r_K + k/K), r_K = (hbar^2 k/(mu K^2))^(1/3), b ~ Rayleigh(sigma_b) truncated at R/2 = 5 sigma_b.
# Data: first-pass CAPDUMP lines (K, b) of 1314 D (200 events, seed 1314); 1320 D as identity check.
import re, math, statistics as st, random
hbar=1.054571817e-34; e=1.602176634e-19; k=8.9875517923e9*e*e; me=9.1093837015e-31; mu=me/2
def sig(K_eV):
    K=K_eV*e; rK=(hbar**2*k/(mu*K*K))**(1/3); return 0.5*math.sqrt(rK*(rK+k/K))
def load(p): return [dict(re.findall(r'(\w+)=(\S+)',l)) for l in open(p) if l.startswith('CAPDUMP ')]
A=load('/home/teddy/Projekty/CREM-QI/audits/data/section-1314/out/runs/D/capdump.txt')
Bq=load('/home/teddy/Projekty/CREM-QI/audits/data/section-1320/out/runs/D/capdump.txt')
K=[float(d['K']) for d in A]; b=[float(d['b']) for d in A]
u=sorted(bb*bb/(2*sig(kk)**2) for bb,kk in zip(b,K))       # Exp(1) if b ~ Rayleigh(sigma_b(K))
n=len(u); D=max(max((i+1)/n-(1-math.exp(-x)), (1-math.exp(-x))-i/n) for i,x in enumerate(u))
lam=math.sqrt(n)*D; pks=2*sum((-1)**(j-1)*math.exp(-2*j*j*lam*lam) for j in range(1,101))
u60=sorted(bb*bb/(2*(60e-12)**2) for bb in b); D60=max(max((i+1)/n-(1-math.exp(-x)), (1-math.exp(-x))-i/n) for i,x in enumerate(u60))
random.seed(1321); sim=[]
for _ in range(2000):
    sim.append(st.median(sig(kk)*math.sqrt(-2*math.log(1-random.random())) for kk in K))
sim.sort(); pred=st.median(sim); lo,hi=sim[50],sim[1949]
print('events %d; median K %.3f eV; median b %.1f pm; b min %.1f max %.1f pm'%(n,st.median(K),1e12*st.median(b),1e12*min(b),1e12*max(b)))
print('sigma_b(K): median %.1f pm, range %.1f-%.1f pm; b/sigma_b median %.3f (Rayleigh: %.3f)'%(1e12*st.median(sig(x) for x in K),1e12*min(sig(x) for x in K),1e12*max(sig(x) for x in K),st.median(bb/sig(kk) for bb,kk in zip(b,K)),math.sqrt(2*math.log(2))))
print('KS u = b^2/(2 sigma_b(K)^2) vs Exp(1): D %.4f, p %.3f;  with fixed 60 pm: D %.4f'%(D,pks,D60))
print('predicted median b from K draws: %.1f pm (95 %% %.1f-%.1f); observed %.1f'%(1e12*pred,1e12*lo,1e12*hi,1e12*st.median(b)))
same=[(d['K'],d['b']) for d in A]==[(d['K'],d['b']) for d in Bq]
print('1320 D (K, b) identical to 1314 D:',same)
res={'R1':pks>=0.01,'R2':lo<=st.median(b)<=hi,'R3':D60>=0.5}
for kk in sorted(res): print(kk,'TAK' if res[kk] else 'NIE')
