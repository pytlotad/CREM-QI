# Audit 1424: hydrogen 1S circle (n 1, L 1) of jobs1325 B (R_H lines, empty field, BOXF 8); one change: KAPPA = KAPR = -1e-6.
# Long (TEND 3e5, local1424): S (SPSH 1, HFCS 0), H (SPSH 1, HFCS 1), X (SPSH 0, HFCS 1), F = 0 / F = 1.
# K (TEND 2000): local1325c and local1424 with SPSH 0, HFCS 0 -- byte control.  Line format: name binary KEY=VAL ...
HB = ('MODE=1 EFIX=1 CANON=1 DIAG=1 XRET=1 LL=1 SRET=1 SAVG=1 CLOCK=3 OMEGA=0 C=137 RR=0 GBAL=0 RCUT=0.05 RCLK=1 MAS=1 CHIP=1 EEV=1 PSTART=1 PHD=1 '
      'PCOR=1 FEM=1 CHIR=1 SPHI=1 EAVG=1 CMD=1 RCOR=0 XROT=2 AEPSI=2 JDIG=1 FORM=1 WAUTO=1 GAM=7.559e-9 KAPPA=-1e-06 KAPR=-1e-06 H=0.0025 BETA=0 '
      'N0=1.0 E0=0 BOXF=8')
MS = {'F0': 'MS1=-0.5 MS2=0.5', 'F1': 'MS1=0.5 MS2=0.5'}
for v, sw in (('H', 'SPSH=1 HFCS=1'), ('S', 'SPSH=1 HFCS=0'), ('X', 'SPSH=0 HFCS=1')):
    for f in ('F0', 'F1'): print(f'{v}_{f} local1424 {HB} {MS[f]} {sw} TEND=300000')
for f in ('F0', 'F1'):
    print(f'K25_{f} local1325c {HB} {MS[f]} TEND=2000')
    print(f'K24_{f} local1424 {HB} {MS[f]} TEND=2000')
