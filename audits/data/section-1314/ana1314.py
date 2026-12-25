# Audit 1314 analysis: rules R1-R4 of prereg1314.txt.  CAPDUMP = first pass of each event (forced-capture mode: no stochastic photon
# in this pass, so a bound outcome there is photonless); CAPDUMP2 = the forced-photon replay.  Channels p-Ps / o-Ps separately.
import re, collections, math
O='/home/teddy/Projekty/CREM-QI/audits/data/section-1314/out/runs'
kv=lambda l: dict(re.findall(r'(\w+)=(\S+)',l))
B=('Para-Positronium','Ortho-Positronium')
res={}; F={}
for t in ('D','DN'):
    rows=[(l.split()[0],kv(l)) for l in open(O+'/'+t+'/capdump.txt')]
    p1=[d for k,d in rows if k=='CAPDUMP']; p2=[d for k,d in rows if k=='CAPDUMP2']
    c1=collections.Counter(d['out'] for d in p1); c2=collections.Counter(d['out'] for d in p2)
    fake=[d for d in p1 if d['out'] in B]
    F[t]=(len(p1),c1,c2,fake)
    print('%s: first pass %d %s' % (t,len(p1),dict(c1)))
    print('    forced replay %d %s' % (len(p2),dict(c2)))
    if fake:
        bs=sorted(float(d['b'])*1e12 for d in fake); rm=sorted(float(d['rmin'])*1e12 for d in fake)
        dE=[float(d['Ecoul'].split('/')[1])-float(d['Ecoul'].split('/')[0]) for d in fake]
        print('    photonless bound: p-Ps %d, o-Ps %d; b %.1f-%.1f pm, rmin %.3f-%.3f pm, dE %.2f..%.2f eV, rad %s' % (
            c1['Para-Positronium'],c1['Ortho-Positronium'],bs[0],bs[-1],rm[0],rm[-1],min(dE),max(dE),
            ','.join('%.2g'%float(d['rad']) for d in fake[:6])))
    sc=[d for d in p1 if d['out']=='Scattering']
    close=[d for d in sc if float(d['rmin'])<1e-12]
    if close: print('    Scattering with rmin<1 pm: %d, median |dE| %.3g eV' % (len(close),sorted(abs(float(d['Ecoul'].split('/')[1])-float(d['Ecoul'].split('/')[0])) for d in close)[len(close)//2]))
n,c1,c2,fake=F['D']; nN,c1N,c2N,fakeN=F['DN']
res['R1']=len(fake)>=0.05*n
res['R2']=len(fakeN)==0
# R3: forced-replay channel counts D vs DN, two-proportion z per channel (p-Ps and o-Ps), |z| > 2 in either
def z(a,na,b,nb):
    p=(a+b)/(na+nb); s=math.sqrt(p*(1-p)*(1/na+1/nb)) if 0<p<1 else float('inf'); return (a/na-b/nb)/s
nd=sum(c2.values()); ndn=sum(c2N.values())
zs={ch:z(c2[ch],max(nd,1),c2N[ch],max(ndn,1)) for ch in B}
print('forced replay channel shares D %s / DN %s, z %s' % ({k:c2[k] for k in B},{k:c2N[k] for k in B},{k:round(v,2) for k,v in zs.items()}))
res['R3']=any(abs(v)>2 for v in zs.values())
res['R4']=all(c1[ch]>0 for ch in B) if fake else False
for k in sorted(res): print(k,'TAK' if res[k] else 'NIE')
