# Audit 1309 analysis: rules R2-R5 of prereg1309.txt (R1 = "F BAJTOWO" line of out/runs1309.log).
import re, math, collections
D='/home/teddy/Projekty/CREM-QI/audits/data'; O=D+'/section-1309/out/runs'; O8=D+'/section-1308/out/runs'
RSTAR=193.30e-15  # point-particle boundary e+e- (comptonBarrierRadius), checked against the printed r
kv=lambda l: dict(re.findall(r'(\w+)=(\S+)',l))
def cap(p): return [l.rstrip('\n') for l in open(p) if l.startswith('CAPDUMP')]
def ev(p): return [kv(l) for l in open(p) if l.startswith('INFLIGHTEVENT1308')]
out=lambda l: kv(l)['out']
strip=lambda l: re.sub(r'out=\S+ ','',l)
res={}
# R2
b0=cap(O+'/B0/capdump.txt'); c=collections.Counter(map(out,b0)); print('B0',len(b0),dict(c))
res['R2']=len(b0)==50 and c['Collision']==50
# R3
b8=cap(O+'/B8/capdump.txt'); e8=ev(O+'/B8/events.txt'); c8=collections.Counter(map(out,b8)); print('B8',len(b8),dict(c8),'events',len(e8))
ch7=[kv(l)['ch'] for l in open(O+'/B8/inflight.txt') if l.startswith('INFLIGHT1307')]
ok=len(e8)==c['Collision']==50 and c8['InflightAnnihilation']==50 and len(ch7)==50
mr=0; mw=0
for e in e8:
    r=float(e['r']); mr=max(mr,abs(r/RSTAR-1)); W=float(e['W_keV']); E=[float(e[k]) for k in ('E1_keV','E2_keV','E3_keV')]
    ok=ok and float(e['P'])==1.0
    if e['ch']=='singlet': mw=max(mw,abs(E[0]-W/2)/W,abs(E[1]-W/2)/W,abs(E[2])/W)
    else: mw=max(mw,abs(sum(E)-W)/W); ok=ok and max(E)<=W/2*(1+1e-12)
chs=collections.Counter(e['ch'] for e in e8)
ok=ok and collections.Counter(ch7)==chs and sorted(map(strip,b0))==sorted(map(strip,b8))
print(' r/r*-1 max %.2e, photons max %.2e, channels %s (1307 print %s)'%(mr,mw,dict(chs),dict(collections.Counter(ch7))))
print(' example triplet:',[ (e['E1_keV'][:8],e['E2_keV'][:8],e['E3_keV'][:8]) for e in e8 if e['ch']=='triplet'][:2])
res['R3']=ok and mr<1e-6 and mw<1e-12
# R4
b1=cap(O+'/B1/capdump.txt'); e1=ev(O+'/B1/events.txt'); print('B1',len(b1),'events',len(e1))
res['R4']=len(e1)==0 and sorted(b1)==sorted(b0)
# R5
ok=True
for t,n,ns in (('S5',7,7),('S8',46,23)):
    new=ev(O+'/'+t+'/events.txt'); old=ev(O8+'/'+t+'/events.txt')
    key=lambda e: tuple(sorted(e.items()))
    extra=collections.Counter(map(key,new))-collections.Counter(map(key,old)); miss=collections.Counter(map(key,old))-collections.Counter(map(key,new))
    ex=[dict(k) for k in extra]
    cn=cap(O+'/'+t+'/capdump.txt'); co=cap(O8+'/'+t+'/capdump.txt')
    dn=collections.Counter(cn)-collections.Counter(co); do=collections.Counter(co)-collections.Counter(cn)
    sing=sum(e['ch']=='singlet' for e in new)
    good=(len(new)==n and sing==ns and not miss and len(ex)==1 and abs(float(ex[0]['r'])/RSTAR-1)<1e-6
          and abs(float(ex[0]['b'])-2.501043e-11)<1e-16 and len(dn)==1 and len(do)==1
          and strip(list(dn)[0])==strip(list(do)[0]) and out(list(do)[0])=='Collision' and out(list(dn)[0])=='InflightAnnihilation')
    print(t,'events',len(new),'singlet',sing,'triplet',len(new)-sing,'extra',[(e['b'],e['ch'],e['r']) for e in ex],'capdump diff',len(dn),len(do),good)
    ok=ok and good
res['R5']=ok
# report: share of the Born contact probability in the 1308 Collision events (Rayleigh ensemble, 0,5 eV)
coll=[float(kv(l)['b']) for l in cap(O8+'/N0/capdump.txt') if out(l)=='Collision']
tot=0; sh=0
for l in open(D+'/section-1307/out/runs/A05/inflight.txt'):
    if l.startswith('INFLIGHT1307'):
        d=kv(l); p=float(d['P2gBorn'])+float(d['P3gBorn']); tot+=p
        if any(abs(float(d['b'])-b)<1e-16 for b in coll): sh+=p
print('Rayleigh 0,5 eV: Collision in N0 %d of 200, share of sum(P2gBorn+P3gBorn) %.4f (plane wave, diag1309: 0,0604)'%(len(coll),sh/tot))
for k in sorted(res): print(k,'TAK' if res[k] else 'NIE')
