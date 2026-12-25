# Audit 1315 analysis: rules R2-R6 of prereg1315.txt (R1 = "F BAJTOWO" line of out/runs1315.log).
# WORKISUM1315 per event: dE (Coulomb pair energy), dEcons (conservedParticleEnergy), work of Coulomb / dipole-dipole / Darwin /
# charge-dipole (remainder), dU of U_dd (and its part from the moments turning), Darwin, U_cd; the same up to the periapsis (_in).
import re, statistics as st, collections
O='/home/teddy/Projekty/CREM-QI/audits/data/section-1315/out/runs'; O11='/home/teddy/Projekty/CREM-QI/audits/data/section-1311/out/runs'
kv=lambda l: dict(re.findall(r'(\w+)=(\S+)',l))
def cap(p): return [l for l in open(p) if 'out=Unresolved' not in l]
res={}
res['R2']=all(collections.Counter(cap(O+'/I_b%d/capdump.txt'%b))==collections.Counter(cap(O11+'/AC_b%d/capdump.txt'%b)) for b in (30,60))
med=lambda x: st.median(x) if x else float('nan')
R={}
for t in ('I_b30','IR_b30','I_b60','IR_b60'):
    S=[{k:(float(v) if k!='out' else v) for k,v in kv(l).items()} for l in open(O+'/'+t+'/worksum.txt')]
    sc=[d for d in S if d['out']=='Scattering']
    print('%s: %d events %s'%(t,len(S),dict(collections.Counter(d['out'] for d in S))))
    clo=[abs(d['dE']-(d['Wdd']+d['WD']+d['Wcd']))/abs(d['dE']) for d in sc]
    pos=[abs(d['Wdd_in']+(d['dUdd_in']-d['dUdd_mom_in']))/max(abs(d['Wdd_in']),1e-30) for d in sc]
    cd=[abs(d['Wcd'])/abs(d['dE']) for d in sc]
    dD=[abs(d['WD']+d['dUD'])/abs(d['dE']) for d in sc]
    R[t]=dict(clo=med(clo),pos=med(pos),cd=med(cd),dD=med(dD))
    print('  Scattering %d: med |dE| %.4g eV; closure %.3g; dd position identity %.3g; |Wcd|/|dE| %.3g; |WD+dUD|/|dE| %.3g'%(len(sc),med([abs(d['dE']) for d in sc]),R[t]['clo'],R[t]['pos'],R[t]['cd'],R[t]['dD']))
    print('  medians: Wdd %.4g, dUdd_mom %.4g, WD %.4g, Wcd %.4g, dEcons %.4g; in: Wdd %.4g, Wcd %.4g, dUcd %.4g'%(
        med([d['Wdd'] for d in sc]),med([d['dUdd_mom'] for d in sc]),med([d['WD'] for d in sc]),med([d['Wcd'] for d in sc]),med([d['dEcons'] for d in sc]),
        med([d['Wdd_in'] for d in sc]),med([d['Wcd_in'] for d in sc]),med([d['dUcd_in'] for d in sc])))
    for d in sc[:5]: print('   dE %+.4f dEcons %+.4f | Wdd %+.4f (mom %+.4f) WD %+.4f Wcd %+.4f | in: Wdd %+.2f Wcd %+.2f dUcd %+.2f dUdd %+.2f'%(d['dE'],d['dEcons'],d['Wdd'],d['dUdd_mom'],d['WD'],d['Wcd'],d['Wdd_in'],d['Wcd_in'],d['dUcd_in'],d['dUdd_in']))
    for d in [d for d in S if d['out'] in ('Para-Positronium','Ortho-Positronium')][:4]: print('   %s dE %+.3f Wdd %+.3f (mom %+.3f) WD %+.3f Wcd %+.3f'%(d['out'],d['dE'],d['Wdd'],d['dUdd_mom'],d['WD'],d['Wcd']))
res['R3']=R['IR_b30']['clo']<=0.1
res['R4']=R['IR_b30']['pos']<=0.05
res['R5']=R['IR_b30']['cd']<=0.1
res['R6']=R['IR_b30']['dD']<=0.1
for k in sorted(res): print(k,'TAK' if res[k] else 'NIE')
