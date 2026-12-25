# Audit 1318 analysis: rules R1-R5 of prereg1318.txt.
import math, re, statistics as st
O='/home/teddy/Projekty/CREM-QI/audits/data/section-1318/out'
def kv(t): return {t[i]:t[i+1] for i in range(1,len(t)-1,2)}
D={}
for l in open(O+'/coarse1318.txt'):
    d={k:float(v) for k,v in kv(l.split()).items()}; D[(d['s'],int(d['cfg']),int(d['NH']))]=d
P17={}
for l in open('/home/teddy/Projekty/CREM-QI/audits/data/section-1317/out/ret1317.txt'):
    d={k:float(v) for k,v in kv(l.split()).items()}; P17[(d['s'],int(d['cfg']))]=d
NHS=(4,8,16,32,64,128,256)
med=lambda key,s,nh: st.median(abs(D[(s,c,nh)][key]) for c in range(20))
for s in (1,2,4):
    print('s %g:'%s)
    for nh in NHS:
        print('  NH %4d  RB %.4e  |W| random %.4e  W o-Ps %+.4e  W p-Ps %+.4e'%(nh,med('RB',s,nh),med('Wdiff',s,nh),D[(s,20,nh)]['Wdiff'],D[(s,21,nh)]['Wdiff']))
dumps=[]
print('engine dumps:')
for l in open(O+'/dump1318.txt'):
    print('  '+l.rstrip())
    t=l.split()
    if 'DUMP1318' in t:
        i=t.index('DUMP1318'); d=kv(t[i:]); dumps.append((int(t[1]),float(d['r_pm']),float(d['NH_eff']),int(d['inside'])))
def nheng(b,rmax):
    x=[nh for bb,r,nh,ins in dumps if bb==b and r<=rmax]
    return st.median(x) if x else float('nan')
n30=nheng(30,1.0); n60=nheng(60,3.0)
grid=lambda x: min(NHS,key=lambda g: abs(math.log(g)-math.log(max(x,1e-9))))
print('NH_eng b30 (r <= 1 pm) %.2f -> grid %d ; b60 (r <= 3 pm) %.2f -> grid %d'%(n30,grid(n30) if n30==n30 else -1,n60,grid(n60) if n60==n60 else -1))
res={}
res['R1']=max(abs(D[(1,c,256)]['Wdiff']/P17[(1,c)]['Wdiff']-1) for c in range(22))<=0.02
res['R2']=(n30==n30) and med('Wdiff',1,grid(n30))>=1e-2
res['R3']=(n60==n60) and med('Wdiff',4,grid(n60))>=2e-3
res['R4']=(n30==n30) and n30<32
res['R5']=med('Wdiff',1,8)>=10*med('Wdiff',1,256)
print('R1 detail: max |W(256)/W_1317(512) - 1| = %.3e'%max(abs(D[(1,c,256)]['Wdiff']/P17[(1,c)]['Wdiff']-1) for c in range(22)))
for k in sorted(res): print(k,'TAK' if res[k] else 'NIE')
