# Audit 1310 analysis: rules R2-R5 of prereg1310.txt (R1 = "F BAJTOWO" line of out/runs1310.log).
# dE = final - initial Coulomb pair energy (kinetic + Coulomb; rad is bookkeeping only, not subtracted) of Scattering events.
import re, statistics as st
O='/home/teddy/Projekty/CREM-QI/audits/data/section-1310/out/runs'
kv=lambda l: dict(re.findall(r'(\w+)=(\S+)',l))
def load(t):
    rows=[kv(l) for l in open(O+'/'+t+'/capdump.txt')]
    out={}
    for d in rows: out[d['out']]=out.get(d['out'],0)+1
    sc=[d for d in rows if d['out']=='Scattering']
    dE=[float(d['Ecoul'].split('/')[1])-float(d['Ecoul'].split('/')[0]) for d in sc]
    rm=[float(d['rmin']) for d in sc]
    return out,dE,rm
med=lambda x: st.median([abs(v) for v in x]) if x else float('nan')
M={}
print('%-9s %-34s %-10s %-12s %-12s %-12s'%('run','outcomes','rmin pm','med|dE| eV','max dE eV','min dE eV'))
for b in (25,30,40,60,100):
    for a in ('T3','T5','T7')+(('R3',) if b in (30,60) else ()):
        o,dE,rm=load('%s_b%d'%(a,b)); M[a,b]=med(dE)
        print('%-9s %-34s %-10.4f %-12.4e %-12.4e %-12.4e'%('%s_b%d'%(a,b),o,st.median(rm)*1e12 if rm else float('nan'),M[a,b],max(dE) if dE else float('nan'),min(dE) if dE else float('nan')))
res={}
res['R2']=M['T3',30]>1.0
res['R3']=all(M['T5',b]<=0.1*M['T3',b] for b in (30,40))
res['R4']=all(M['T7',b]<0.01 for b in (25,30,40,60,100) if M['T7',b]==M['T7',b])
res['R5']=all(abs(M['R3',b]/M['T3',b]-1)<1.0 for b in (30,60))
for b in (30,40,60): print('ratio T3/T5 b=%d: %.3g   T5/T7: %.3g'%(b,M['T3',b]/M['T5',b],M['T5',b]/M['T7',b]))
for k in sorted(res): print(k,'TAK' if res[k] else 'NIE')
