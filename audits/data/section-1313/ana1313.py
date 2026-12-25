# Audit 1313 analysis: rules R2-R7 of prereg1313.txt (R1 = "F BAJTOWO" line of out/runs1313.log).
# WORKSUM1313 per event: dE (Coulomb pair energy, first accepted step -> end), W of Mq, qM, MM, T, spin sector, charge-only
# beyond Coulomb; dU of charge-dipole / dipole-dipole / Darwin energies; the same accumulated up to the periapsis (_in).
import re, statistics as st, collections
O='/home/teddy/Projekty/CREM-QI/audits/data/section-1313/out/runs'
kv=lambda l: dict(re.findall(r'(\w+)=(\S+)',l))
def cap(t): return [l for l in open(O+'/'+t+'/capdump.txt') if 'out=Unresolved' not in l]
res={}
res['R2']=all(collections.Counter(cap('N_b%d'%b))==collections.Counter(cap('L_b%d'%b)) for b in (30,60))
med=lambda x: st.median(x) if x else float('nan')
R={}
for b in (30,60):
    S=[{k:(float(v) if k not in ('out',) else v) for k,v in kv(l).items()} for l in open(O+'/L_b%d/worksum.txt'%b)]
    print('b=%d pm: %d events, classes %s'%(b,len(S),dict(collections.Counter(d['out'] for d in S))))
    sc=[d for d in S if d['out']=='Scattering']
    clo=[abs(d['dE']-(d['Wspin']+d['Wq']))/abs(d['dE']) for d in sc]
    add=[abs(d['Wspin']-(d['WMq']+d['WqM']+d['WMM']+d['WT']))/abs(d['Wspin']) for d in sc]
    Dfin=[d['Wspin']+d['dUcd']+d['dUdd'] for d in sc]; Din=[d['Wspin_in']+d['dUcd_in']+d['dUdd_in'] for d in sc]
    frac=[abs(i)/abs(f) for i,f in zip(Din,Dfin)]
    mm=[abs(d['WMM']+d['dUdd'])/abs(d['Wspin']) for d in sc]
    cd=[abs(d['WMq']+d['WqM']+d['WT']+d['dUcd'])/abs(d['Wspin']) for d in sc]
    R[b]=dict(clo=med(clo),add=med(add),frac=med(frac),mm=med(mm),cd=med(cd))
    print('  Scattering %d: median closure %.3g, additivity %.3g, |D_in|/|D| %.3g, |W_MM+dUdd|/|Wspin| %.3g, |W_Mq+W_qM+W_T+dUcd|/|Wspin| %.3g'%(len(sc),R[b]['clo'],R[b]['add'],R[b]['frac'],R[b]['mm'],R[b]['cd']))
    for d in sc[:6]: print('   dE %+.4e  Wspin %+.4e (Mq %+.3e qM %+.3e MM %+.3e T %+.3e)  Wq %+.3e  dU cd/dd %+.2e/%+.2e  in: Wspin %+.3e dE %+.3e'%(d['dE'],d['Wspin'],d['WMq'],d['WqM'],d['WMM'],d['WT'],d['Wq'],d['dUcd'],d['dUdd'],d['Wspin_in'],d['dEin']))
    for d in [d for d in S if d['out']!='Scattering'][:4]: print('   %s dE %+.4e Wspin %+.4e (Mq %+.3e qM %+.3e MM %+.3e T %+.3e) Wq %+.3e'%(d['out'],d['dE'],d['Wspin'],d['WMq'],d['WqM'],d['WMM'],d['WT'],d['Wq']))
res['R3']=R[30]['clo']<=0.1
res['R4']=R[30]['add']<=0.1
res['R5']=R[30]['frac']<=0.5
res['R6']=R[30]['mm']<=0.1
res['R7']=R[30]['cd']<=0.1
for k in sorted(res): print(k,'TAK' if res[k] else 'NIE')
