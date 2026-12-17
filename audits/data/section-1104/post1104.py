# Audit 1104 POST HOC (after the rules): (1) the 2P line of P32 - P12 in successive windows, and its dependence on L.  (2) L(t) of A and of X1 - X4 (posthoc.sh).  python3 -B post1104.py > out/post1104.txt
import os, inspect
D=os.path.dirname(os.path.abspath(__file__))
s=open(os.path.join(D,'ana1104.py')).read(); __file__=os.path.join(D,'ana1104.py'); exec(s[:s.index("pr('bieg")])
src=open(P).read(); i=src.index('def read('); j=src.index('\ndef ',i+5) if '\ndef ' in src[i+5:] else None
body=src[i:].split('\n'); fn=[body[0]]
for l in body[1:]:
    if l and not l[0].isspace(): break
    fn.append(l)
fn='\n'.join(fn).replace('def read(d, nm, n, L, s)','def readw(d, nm, n, L, s, a, e)').replace('slice(int(.8 * m), m)','slice(int(a * m), int(e * m))')
assert 'a * m' in fn; exec(fn)
for ch in ('F0','F1'):
    X=[];Y=[]
    for k in range(1,10):
        a,e=k/10,(k+1)/10
        u,d=readw(RUNS,f'P32_{ch}',2,2.,.5,a,e),readw(RUNS,f'P12_{ch}',2,1.,-.5,a,e)
        v=u['cor']-d['cor']-DIR[2]-u['pr']+d['pr']; X.append(d['L']);Y.append(v)
        pr(f"{ch} okno {a:.1f}-{e:.1f}: odchylka {v:+.3f} MHz | 2P1/2 L-1 {d['L']:+.2e} J-2 {d['J']:+.2e}")
    X,Y=np.array(X),np.array(Y); A=np.polyfit(X,Y,1); pr(f"  {ch}: prosta odchylka = {A[1]:+.3f} + ({A[0]:.0f} MHz) (L-1); rozrzut {np.std(Y-np.polyval(A,X)):.3f} MHz")
a2=1/137.**2; pr(f"nachylenie oczekiwane ze struktury subtelnej -alpha^2/(2 n^3 L^2) ... : {-a2/(2*8)*HA*mu:.0f} MHz na jednostke L")

pr("L - 1 w dziesieciu czesciach biegu (A: pierwsze 100 000)")
for nm,d in (('A_F0',RUNS),)+tuple((f'X{i}',os.path.join(D4,'out','post')) for i in (1,2,3,4)):
    RUNS=d; c,ok=cols(nm); t=c['t']; pr(f"  {nm} "+' '.join(f"{c['L'][(t>=k*1e4)&(t<(k+1)*1e4)].mean()-1:+.4f}" for k in range(10))+f" | J-2 koniec {c['J_tot'][(t>9e4)&(t<1e5)].mean()-2:+.1e} | {'ok' if ok else 'STOP'}")
