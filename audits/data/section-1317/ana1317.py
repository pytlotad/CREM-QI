# Audit 1317 analysis: rules R1-R6 of prereg1317.txt from out/ret1317.txt (RET1317 lines).
import math, statistics as st
O='/home/teddy/Projekty/CREM-QI/audits/data/section-1317/out'
def load(f):
    D={}
    for l in open(O+'/'+f):
        t=l.split(); d={t[i]:t[i+1] for i in range(1,len(t)-1,2)}
        D[(float(d['s']),int(d['cfg']))]={k:float(v) for k,v in d.items()}
    return D
D=load('ret1317.txt'); D2=load('ret1317_NH2.txt')
S=(1,2,4,8,16,32); R=range(20)
med=lambda key,s: st.median(abs(D[(s,c)][key]) for c in R)
print('random spin pairs (20), medians of |.|:')
print('%4s %8s %11s %11s %11s %11s %11s %11s %11s'%('s','rp pm','RB','RA','Wdiff','Wret','Winb','even','odd'))
for s in S: print('%4g %8.4f %11.4e %11.4e %11.4e %11.4e %11.4e %11.4e %11.4e'%(s,D[(s,0)]['rp_pm'],*(med(k,s) for k in ('RB','RA','Wdiff','Wret','Winb','even','odd'))))
for c,name in ((20,'parallel (o-Ps-like)'),(21,'antiparallel (p-Ps-like)')):
    print(name+':')
    for s in S: x=D[(s,c)]; print('  s %4g RB %.4e RA %.4e Wdiff %+.4e Wret %+.4e Winb %+.3e even %.4e odd %.4e'%(s,x['RB'],x['RA'],x['Wdiff'],x['Wret'],x['Winb'],x['even'],x['odd']))
p=lambda f16,f32: math.log2(f16/f32) if f16>0 and f32>0 else float('nan')
pr=p(med('Wdiff',16),med('Wdiff',32)); pp=p(abs(D[(16,20)]['Wdiff']),abs(D[(32,20)]['Wdiff'])); pa=p(abs(D[(16,21)]['Wdiff']),abs(D[(32,21)]['Wdiff']))
pR=p(med('RB',16),med('RB',32))
print('exponent p = log2 W(16)/W(32): random %.3f parallel %.3f antiparallel %.3f; pointwise RB %.3f'%(pr,pp,pa,pR))
res={}
res['R1']=max(abs(D[(s,c)]['Winb']) for s in S for c in (20,21))<=1e-8
res['R2']=med('RB',32)<=0.1*med('RB',1)
res['R3']=med('RA',32)>=3*med('RB',32)
res['R4']=all(abs(D[(1,c)]['Wdiff'])>=1e-4 for c in (20,21))
res['R5']=all(0.25<=x<=0.75 for x in (pr,pp,pa))
ch=max(max(abs(D2[k][q]/D[k][q]-1) for q in ('RB','Wdiff') if D[k][q]!=0) for k in D2)
print('history: max |X(NH 1024)/X(NH 512) - 1| (RB, Wdiff) = %.3e'%ch)
res['R6']=ch<=1e-2
for k in sorted(res): print(k,'TAK' if res[k] else 'NIE')
