# Audit 1316 analysis: rules R1-R5 of prereg1316.txt from out/ham1316.txt (HAM1316 lines).
import re, statistics as st
O='/home/teddy/Projekty/CREM-QI/audits/data/section-1316/out'
def load(f):
    D={}
    for l in open(O+'/'+f):
        t=l.split(); d={t[i]:t[i+1] for i in range(1,len(t)-1,2)}
        D[(float(d['s']),int(d['cfg']))]={k:float(v) for k,v in d.items()}
    return D
D=load('ham1316.txt'); D2=load('ham1316_N2.txt')
S=(1,2,4,8,16,32); R=range(20)
med=lambda key,s: st.median(D[(s,c)][key] for c in R)
print('random spin pairs (20), medians:')
print('%4s %8s %12s %12s %12s %12s %12s %12s %12s'%('s','rp pm','prec','force','def','def_force','def_align','mean_def','ident'))
for s in S: print('%4g %8.4f %12.4e %12.4e %12.4e %12.4e %12.4e %12.4e %12.4e'%(s,D[(s,0)]['rp_pm'],med('prec',s),med('force',s),med('def',s),med('def_force',s),med('def_align',s),med('mean_def',s),med('ident',s)))
for c,name in ((20,'parallel (o-Ps-like)'),(21,'antiparallel (p-Ps-like)')):
    print(name+':')
    for s in S: x=D[(s,c)]; print('  s %4g prec %.4e force %.4e def %.4e (force %.4e align %.4e) mean_def %.4e ident %.2e'%(s,x['prec'],x['force'],x['def'],x['def_force'],x['def_align'],x['mean_def'],x['ident']))
res={}
res['R1']=max(x['ident'] for x in D.values())<=1e-8
res['R2']=med('prec',32)<=0.1*med('prec',1)
res['R3']=med('force',32)<=0.1*med('force',1)
res['R4']=med('def',32)>=0.5*med('def',1) and med('def',1)>=1e-4
res['R5']=max(x['split_resid'] for x in D.values())<=1e-8
dn=max(abs(D2[k]['def']/D[k]['def']-1) for k in D2)
print('quadrature: max |def(N=1601)/def(N=801) - 1| = %.3e'%dn)
for k in sorted(res): print(k,'TAK' if res[k] else 'NIE')
