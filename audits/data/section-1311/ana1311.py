# Audit 1311 analysis: rules R2-R6 of prereg1311.txt (R1 = "F BAJTOWO" line of out/runs1311.log).
# dE = final - initial Coulomb pair energy of Scattering events; bound outcomes counted per channel.
import re, statistics as st, filecmp
O='/home/teddy/Projekty/CREM-QI/audits/data/section-1311/out/runs'; O10='/home/teddy/Projekty/CREM-QI/audits/data/section-1310/out/runs'
kv=lambda l: dict(re.findall(r'(\w+)=(\S+)',l))
def load(t):
    rows=[kv(l) for l in open(O+'/'+t+'/capdump.txt')]; out={}
    for d in rows: out[d['out']]=out.get(d['out'],0)+1
    dE=[float(d['Ecoul'].split('/')[1])-float(d['Ecoul'].split('/')[0]) for d in rows if d['out']=='Scattering']
    return out,dE
M={}
for b in (30,60):
    for a in ('A0','AC','AD','AR','ACD'):
        o,dE=load('%s_b%d'%(a,b)); M[a,b]=st.median([abs(x) for x in dE]) if dE else float('nan')
        print('%-8s %-62s med|dE| %.4e  max %.4e  min %.4e'%('%s_b%d'%(a,b),o,M[a,b],max(dE) if dE else float('nan'),min(dE) if dE else float('nan')))
res={}
res['R2']=all(filecmp.cmp(O+'/A0_b%d/capdump.txt'%b,O10+'/T3_b%d/capdump.txt'%b,shallow=False) for b in (30,60))
red=lambda a: all(M[a,b]<=0.1*M['A0',b] for b in (30,60))
res['R3']=red('AC'); res['R4']=red('AD'); res['R5']=red('AR'); res['R6']=red('ACD')
for a in ('AC','AD','AR','ACD'): print(a,'ratio to A0: b30 %.3g  b60 %.3g'%(M[a,30]/M['A0',30],M[a,60]/M['A0',60]))
for k in sorted(res): print(k,'TAK' if res[k] else 'NIE')
