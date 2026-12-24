# Audit 1309, POST HOC (not a verdict): rules R3/R5 re-checked with r* as printed by the engine (1.933035389359e-13 m) instead of
# the rounded 193,30 fm of ana1309.py, and with the one B0 event that does not reach r* checked separately.
import re, collections
O='/home/teddy/Projekty/CREM-QI/audits/data/section-1309/out/runs'; O8='/home/teddy/Projekty/CREM-QI/audits/data/section-1308/out/runs'
RS=1.933035389359e-13
kv=lambda l: dict(re.findall(r'(\w+)=(\S+)',l)); strip=lambda l: re.sub(r'out=\S+ ','',l.rstrip('\n'))
b0=[l for l in open(O+'/B0/capdump.txt')]; b8=[l for l in open(O+'/B8/capdump.txt')]
e8=[kv(l) for l in open(O+'/B8/events.txt')]
bd=[e for e in e8 if abs(float(e['r'])/RS-1)<1e-9]; pe=[e for e in e8 if abs(float(e['r'])/RS-1)>=1e-9]
print('B8 at r* (rel 1e-9): %d; elsewhere: %s'%(len(bd),[(e['r'],e['ch']) for e in pe]))
print('B8 boundary channels', dict(collections.Counter(e['ch'] for e in bd)))
d0=collections.Counter(map(strip,b0))-collections.Counter(map(strip,b8))
print('B0 CAPDUMP lines without B8 twin (out field ignored):', len(d0), [kv(l)['rmin'] for l in d0])
sc=[l for l in b0 if 'out=Scattering' in l][0]; tw=[l for l in b8 if kv(l)['rmin']==kv(sc)['rmin']]
print('B0 Scattering:', strip(sc)[:120]); print('B8 twin      :', strip(tw[0])[:120] if tw else None)
for t in ('S5','S8'):
    new=[kv(l) for l in open(O+'/'+t+'/events.txt')]; ex=[e for e in new if abs(float(e['r'])/RS-1)<1e-9]
    cn=collections.Counter(open(O+'/'+t+'/capdump.txt')); co=collections.Counter(open(O8+'/'+t+'/capdump.txt'))
    dn=list(cn-co); do=list(co-cn)
    print(t, len(new), 'singlet', sum(e['ch']=='singlet' for e in new), 'at r*', [(e['b'],e['ch']) for e in ex],
          'CAPDUMP differs only in out:', len(dn)==len(do)==1 and strip(dn[0])==strip(do[0]), kv(do[0])['out'], '->', kv(dn[0])['out'])
