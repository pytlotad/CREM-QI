# Audit 1147: D21(H) theory of Karshenboim & Ivanov, PLB 524, 259 (2002), hep-ph/0109128
# (ar5iv rendering, read by web-fetch agent): eq.(5), Tab. II, Tab. III.  E_F of Eides (407).
from math import log,pi
a=1/137.035999177; EF=1418840.11          # kHz
mM=9.1093837139e-31/1.67262192595e-27; muN=5.5856946893/2   # mu_p/mu_N
I=0.5; mu_muB=muN*mM                         # mu_p / mu_B
pre=a*a*EF
t_breit=5/8
t_a1=a/pi*(8/15*log(2)-7/10)
t_a2=a/pi*((16/3*log(2)-7)*log(a)-5.22123)
t_rec=mM*(-9/8+(log(2)/2-7/32)*(1-(1/mu_muB)*(I*mM))-(145/128-7/8*log(2))*mu_muB/mM/I)
out=[]
def P(s): print(s); out.append(s)
P('Q2  czlon Breita (Za)^2 E_F 5/8 = %.3f kHz; 1146 (Dirac, pelny) +47.226 kHz -> roznica %.3f kHz (rzad (Za)^4)'%(pre*t_breit,47.226-pre*t_breit))
P('    5/8 = c_2 - c_1 z 1146 (2.125 - 1.500) dokladnie')
for n,t in (('a(Za)^2: (a/pi)(8/15 ln2 - 7/10)',t_a1),('a(Za)^2: (a/pi)[(16/3 ln2 - 7) ln(Za) - 5.22123]',t_a2),('odrzut (Za)^2 m/M (z mu_p, I)',t_rec)):
    P('    %-55s %+8.3f kHz'%(n,pre*t))
s5=pre*(t_breit+t_a1+t_a2+t_rec)
P('    suma rownania (5) = %.3f kHz (zrodlo Tab. II: 48.937)'%s5)
P('    D21(4) QED +0.018(3), D21(Nucl) -0.002 -> teoria 48.953(3) kHz (Tab. II)')
k2=177556.8343; s2=0.0067; h1=1420405.751768
D=8*k2-h1; sD=8*s2
P('Q3  D21 z pomiarow: 8 x Kolachevsky 2009 - Hellwig 1970 = %.3f(%.3f) kHz; teoria - pomiar = %+.3f kHz = %+.2f sigma'%(D,sD,48.953-D,(48.953-D)/(sD**2+0.003**2)**0.5))
P('    (zrodlo porownuje ze starszymi: Rothery-Hessels 2000 48.53(23), -1.8 sigma; Heberle 1956 49.13(40), +0.4 sigma)')
P('    w jednostkach: teoria D21 = %.6f MHz = %.4e ueV'%(48.953e-3,48.953e-3*4.135667696e-3))
open('out1147.txt','w').write('\n'.join(out)+'\n')
