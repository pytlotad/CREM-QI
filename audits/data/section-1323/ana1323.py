# Audit 1323 analysis: rules R1-R4 of prereg1323.txt.  Events keyed by (K, b) of their CAPDUMP lines; a CAPDUMP2 line is the
# forced replay of the event with the same key.
import re, collections, hashlib
O='/home/teddy/Projekty/CREM-QI/audits/data/section-1323/out/runs'
kv=lambda l: dict(re.findall(r'(\w+)=(\S+)',l))
def cap(t):
    E=collections.defaultdict(list)
    for l in open(O+'/'+t+'/capdump.txt'):
        d=kv(l); E[(d['K'],d['b'])].append((l.split()[0],l.strip()))
    return {k:sorted(v) for k,v in E.items()}
def capline(t):
    s=open(O+'/'+t+'/summary.txt').read(); m=re.search(r'Capture observables.*',s); return m.group(0) if m else ''
def h(t,f): return hashlib.md5(open(O+'/'+t+'/'+f,'rb').read()).hexdigest()[:10]
T=['X1','X2','X3','X4','W1','W2','D1','D2']
for t in T: print('%s summary %s err %s capdump %s | %s'%(t,h(t,'summary.txt'),h(t,'err.txt'),h(t,'capdump.txt'),capline(t)[:110]))
def differing(a,b):
    A,B=cap(a),cap(b); return sorted(k for k in set(A)|set(B) if A.get(k)!=B.get(k))
X=['X1','X2','X3','X4']; diff=set()
for i in range(4):
    for j in range(i+1,4):
        d=differing(X[i],X[j]); diff|=set(d); print('%s vs %s: %d events differ'%(X[i],X[j],len(d)))
unres=0
for k in sorted(diff):
    print('event K=%s b=%s:'%k)
    for t in X:
        for kind,l in cap(t).get(k,[]):
            d=kv(l); print('   %s %-8s out=%-18s rmin=%s rad=%s t=%s'%(t,kind,d['out'],d['rmin'],d['rad'],d['t']))
            if d['out']=='Unresolved': unres+=1
res={}
res['R1']=len(set(capline(t) for t in X))>1
res['R2']=bool(diff) and all(any(kv(l)['out']=='Unresolved' for t in X for kind,l in cap(t).get(k,[])) for k in diff)
res['R3']=h('W1','summary.txt')==h('W2','summary.txt') and h('W1','capdump.txt')==h('W2','capdump.txt') and h('W1','err.txt')==h('W2','err.txt')
res['R4']=h('D1','summary.txt')==h('D2','summary.txt') and h('D1','capdump.txt')==h('D2','capdump.txt') and h('D1','err.txt')==h('D2','err.txt')
print('W vs X4 differing events: %d'%len(differing('W1','X4')))
for k in sorted(res): print(k,'TAK' if res[k] else 'NIE')
