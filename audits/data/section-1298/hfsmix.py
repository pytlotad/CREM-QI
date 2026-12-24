# audit 1298 (written before the prereg, recreated identically): second-order off-diagonal hfs, hydrogen 2P (l = 1, s = I = 1/2).
# H_hfs = a K.I, K = L - S + 3 (S.r^) r^ (g_s = 2) -> within l = 1: K = L + (4/5) S - (3/5) S_j {L_j, L_i};
# a = C/(24 a0^3), C/a0^3 = (3/8) x 1420.4 MHz (1S hfs); fine structure 10969 MHz.
import numpy as np
def jm(j):
    d=int(round(2*j+1)); m=np.arange(j,-j-1,-1)
    Jz=np.diag(m); Jp=np.zeros((d,d))
    for i in range(1,d): Jp[i-1,i]=np.sqrt(j*(j+1)-m[i]*(m[i]+1))
    return [(Jp+Jp.T)/2,(Jp-Jp.T)/(2j),Jz]
L=jm(1); S=jm(0.5); I=jm(0.5); e3,e2=np.eye(3),np.eye(2)
k=lambda a,b,c: np.kron(np.kron(a,b),c)
Lf=[k(x,e2,e2) for x in L]; Sf=[k(e3,x,e2) for x in S]; If=[k(e3,e2,x) for x in I]
K=[Lf[i]+0.8*Sf[i]-0.6*sum(Sf[j]@(Lf[j]@Lf[i]+Lf[i]@Lf[j]) for j in range(3)) for i in range(3)]
H=sum(K[i]@If[i] for i in range(3))
J=[Lf[i]+Sf[i] for i in range(3)]; F=[J[i]+If[i] for i in range(3)]
J2=sum(x@x for x in J); F2=sum(x@x for x in F)
a=1420.4*3/8/24; DFS=10969.0
Hfs=DFS*(J2-0.75*np.eye(12))/3
w=np.linalg.eigvalsh(Hfs+a*H); wj,vj=np.linalg.eigh(J2+0.001*F2)
seen=set()
for idx in range(12):
    v=vj[:,idx]; j2=round(float(np.real(v.conj()@J2@v)),2); f2=round(float(np.real(v.conj()@F2@v)),2)
    if (j2,f2) in seen: continue
    seen.add((j2,f2)); e1=float(np.real(v.conj()@(Hfs+a*H)@v)); ex=w[np.argmin(abs(w-e1))]
    print(f"j(j+1) {j2:.2f} F(F+1) {f2:.2f} first order {e1:.6f} MHz, second-order shift {(ex-e1)*1e3:+.4f} kHz")
