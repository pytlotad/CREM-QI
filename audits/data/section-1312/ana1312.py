# Audit 1312 analysis: rules R2-R6 of prereg1312.txt (R1 = "F BAJTOWO" line of out/runs1312.log).
# dE = final - initial Coulomb pair energy of Scattering events; bound outcomes counted per channel (p-Ps / o-Ps).
import re, statistics as st
O='/home/teddy/Projekty/CREM-QI/audits/data/section-1312/out/runs'; O11='/home/teddy/Projekty/CREM-QI/audits/data/section-1311/out/runs'
kv=lambda l: dict(re.findall(r'(\w+)=(\S+)',l))
def load(p):
    rows=[kv(l) for l in open(p)]; out={}
    for d in rows: out[d['out']]=out.get(d['out'],0)+1
    dE=[float(d['Ecoul'].split('/')[1])-float(d['Ecoul'].split('/')[0]) for d in rows if d['out']=='Scattering']
    return out,dE
M={}
for b in (30,60):
    for a in ('A0','OMq','OqM','OMM','OT','OALL'):
        o,dE=load('%s/%s_b%d/capdump.txt'%(O,a,b)); M[a,b]=st.median([abs(x) for x in dE]) if dE else float('nan')
        print('%-9s %-64s med|dE| %.4e  max %.4e  min %.4e'%('%s_b%d'%(a,b),o,M[a,b],max(dE) if dE else float('nan'),min(dE) if dE else float('nan')))
res={}
ok=True
for b in (30,60):
    o,dA=load('%s/AD_b%d/capdump.txt'%(O11,b)); o2,dO=load('%s/OALL_b%d/capdump.txt'%(O,b))
    good=len(dO)==20 and all(abs(x-dA[0])<1e-4 for x in dO)
    print('OALL vs 1311 AD b=%d: AD %.6e, OALL range %.6e..%.6e -> %s'%(b,dA[0],min(dO) if dO else float('nan'),max(dO) if dO else float('nan'),good)); ok=ok and good
res['R2']=ok
res['R3']=M['OqM',30]<=0.1*M['A0',30]
res['R4']=M['OMq',30]<=0.1*M['A0',30]
res['R5']=M['OMM',30]<=0.1*M['A0',30]
res['R6']=M['OT',30]<=0.1*M['A0',30]
for a in ('OMq','OqM','OMM','OT','OALL'): print(a,'ratio to A0: b30 %.3g  b60 %.3g'%(M[a,30]/M['A0',30],M[a,60]/M['A0',60]))
for k in sorted(res): print(k,'TAK' if res[k] else 'NIE')
