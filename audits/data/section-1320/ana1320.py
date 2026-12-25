# Audit 1320 analysis: rules R1-R5 of prereg1320.txt.  CAPDUMP = first (photon-free) pass, CAPDUMP2 = forced-photon replay
# (as 1314); summary line "Capture observables" for sigma_capture and para:ortho.  Channels p-Ps / o-Ps separately.
import re, collections, math
O='/home/teddy/Projekty/CREM-QI/audits/data/section-1320/out/runs'
O14='/home/teddy/Projekty/CREM-QI/audits/data/section-1314/out/runs/D'
kv=lambda l: dict(re.findall(r'(\w+)=(\S+)',l))
B=('Para-Positronium','Ortho-Positronium')
def summ(path):
    t=open(path+'/summary.txt').read()
    m=re.search(r'sigma_capture = (\S+) \+/- (\S+) barn.*?para:ortho = (\S+?):(\S+?);',t); k=re.search(r'event by event \(audit 551\) = (\S+) \+/- (\S+)',t)
    return float(m.group(1)),float(m.group(2)),float(m.group(3)),float(m.group(4)),float(k.group(1)),re.search(r'Capture observables.*',t).group(0)
def caps(path):
    rows=[(l.split()[0],kv(l)) for l in open(path+'/capdump.txt')]
    return [d for k,d in rows if k=='CAPDUMP'],[d for k,d in rows if k=='CAPDUMP2']
V={}
for t in ('D','T','ALL'):
    s=summ(O+'/'+t); p1,p2=caps(O+'/'+t); c1=collections.Counter(d['out'] for d in p1); c2=collections.Counter(d['out'] for d in p2)
    close=[abs(float(d['Ecoul'].split('/')[1])-float(d['Ecoul'].split('/')[0])) for d in p1 if d['out']=='Scattering' and float(d['rmin'])<1e-12]
    V[t]=dict(s=s,c1=c1,c2=c2,close=close)
    print('%-3s sigma %.2f +- %.2f b  para:ortho %.4f:%.4f  <s/sK> %.4f' % ((t,)+s[:5]))
    print('    first pass %s ; forced replay %s ; close passes (rmin<1 pm) |dE| %s' % (dict(c1),dict(c2),['%.3g'%x for x in close]))
def z(a,na,b,nb):
    p=(a+b)/(na+nb); s=math.sqrt(p*(1-p)*(1/na+1/nb)) if 0<p<1 else float('inf'); return (a/na-b/nb)/s
res={}
res['R1']=summ(O+'/D')[5]==summ(O14)[5]
d=V['D']
for t in ('T','ALL'):
    v=V[t]; ds=v['s'][0]-d['s'][0]
    zs={ch:z(v['c2'][ch],sum(v['c2'].values()),d['c2'][ch],sum(d['c2'].values())) for ch in B}
    print('%s - D: dsigma %+.3f b (%.4f %%, %.4f sigma_err); z p-Ps %.3f o-Ps %.3f; para %+.4f ortho %+.4f' % (t,ds,100*ds/d['s'][0],ds/d['s'][1],zs[B[0]],zs[B[1]],v['s'][2]-d['s'][2],v['s'][3]-d['s'][3]))
    if t=='T':
        res['R2']=abs(ds)<=0.1*d['s'][1]; res['R3']=all(abs(x)<=2 for x in zs.values()); res['R4']=all(v['c1'][ch]==0 for ch in B)
    else:
        res['R5']=abs(ds)<=0.1*d['s'][1]
for k in sorted(res): print(k,'TAK' if res[k] else 'NIE')
