# Audit 1104: 12 runs of local1104 FORM 1, W 0.25, DX 0.05, GAM = 1 / (2 tau_2P) = 7.559e-9, XROT 2, AEPSI 2, JDIG 1.  Groups A - D: 2P1/2, U0 1e-5, displaced starts; P: 2P1/2 and 2P3/2 at U0 2e-7 from the target.
import math
B = "MODE=1 EFIX=1 CANON=1 DIAG=1 XRET=1 LL=1 SRET=1 SAVG=1 CLOCK=3 OMEGA=0 C=137 RR=0 GBAL=0 RCUT=0.05 RCLK=1 MAS=1 CHIP=1 EEV=1 PSTART=1 PHD=1 PCOR=1 FEM=1 CHIR=1 SPHI=1 EAVG=1 CMD=1 RCOR=0 XROT=2 AEPSI=2 JDIG=1 FORM=1 W=0.25 DX=0.05 GAM=7.559e-9 TEND=200000"
MS = {'A': {'F0': (.5, -.5), 'F1': (-.5, -.5)}, 'D': {'F0': (-.5, .5), 'F1': (.5, .5)}}   # 2P1/2, 2P3/2 as in 1096 / 1099
def job(nm, st, ch, J, L, U): m = MS[st][ch]; print(f"{nm}_{ch} {B} N0={J} E0={math.sqrt(max(0., 1 - (L / J) ** 2)):.10f} MS1={m[0]} MS2={m[1]} KAPPA=-{U} KAPR=-{U}")
for ch in ('F0', 'F1'): job('P12', 'A', ch, 2., 1., 2e-7); job('P32', 'D', ch, 2., 2., 2e-7)
for nm, J, L in (('A', 2.02, 1.), ('B', 2., 1.02), ('C', 2., .98), ('D', 1.98, 1.)):
    for ch in ('F0', 'F1'): job(nm, 'A', ch, J, L, 1e-5)
