# Audit 1319 analysis: rules R1-R4 of prereg1319.txt.  dE = final - initial Coulomb pair energy of Scattering events (1311).
import re, statistics as st, collections
O='/home/teddy/Projekty/CREM-QI/audits/data/section-1319/out/runs'
O13='/home/teddy/Projekty/CREM-QI/audits/data/section-1313/out/runs'
kv=lambda l: dict(re.findall(r'(\w+)=(\S+)',l))
def load(path):
    R=[kv(l) for l in open(path)]
    dE=[float(d['Ecoul'].split('/')[1])-float(d['Ecoul'].split('/')[0]) for d in R if d['out']=='Scattering']
    return collections.Counter(d['out'] for d in R), dE
SW={30:677.8,60:21.64}
M={}
for b in (30,60):
    print('b = %d pm (swing to periapsis, 1313: %.4g eV):'%(b,SW[b]))
    for v in ('N','Mq','qM','MM','T','ALL'):
        c,dE=load('%s/%s_b%d/capdump.txt'%(O,v,b)); M[v,b]=st.median([abs(x) for x in dE]) if dE else float('nan')
        print('  %-4s %-70s n %2d med|dE| %.4e eV (%.2e swing) max %+.3e min %+.3e'%(v,dict(c),len(dE),M[v,b],M[v,b]/SW[b],max(dE) if dE else 0,min(dE) if dE else 0))
cap=lambda p:[l for l in open(p) if 'out=Unresolved' not in l]
res={}
res['R1']=all(collections.Counter(cap('%s/N_b%d/capdump.txt'%(O,b)))==collections.Counter(cap('%s/N_b%d/capdump.txt'%(O13,b))) for b in (30,60))
res['R2']=min(M[v,30] for v in ('Mq','qM','MM','T'))<=0.2*M['N',30]
res['R3']=M['ALL',30]<=0.1*M['N',30]
res['R4']=M['ALL',60]<=0.1*M['N',60]
for v in ('Mq','qM','MM','T','ALL'): print('ratio %s/N: b30 %.3f  b60 %.3f'%(v,M[v,30]/M['N',30],M[v,60]/M['N',60]))
for k in sorted(res): print(k,'TAK' if res[k] else 'NIE')
