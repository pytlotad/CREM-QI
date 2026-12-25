# Audit 1335: basins and capture of line A (1273-1275) in track 1116 (local1325, form-P settings of jobs1325, circular orbits).  28 runs.
HB = ('MODE=1 EFIX=1 CANON=1 DIAG=1 XRET=1 LL=1 SRET=1 SAVG=1 CLOCK=3 OMEGA=0 C=137 RR=0 GBAL=0 RCUT=0.05 RCLK=1 MAS=1 CHIP=1 EEV=1 PSTART=1 PHD=1 '
      'PCOR=1 FEM=1 CHIR=1 SPHI=1 EAVG=1 CMD=1 RCOR=0 XROT=2 AEPSI=2 JDIG=1 FORM=1 WAUTO=1 GAM=7.559e-9 KAPPA=-2e-07 KAPR=-2e-07 H=0.0025 BETA=0')
PB = ('MODE=1 M1=1.000000000 G1=2.00231930436 EFIX=1 CANON=1 DIAG=1 XRET=1 LL=1 SRET=1 SAVG=1 CLOCK=3 OMEGA=0 C=137 RR=0 GBAL=0 RCUT=0.05 RCLK=1 MAS=1 '
      'CHIP=1 EEV=1 PSTART=1 PHD=1 PCOR=1 FEM=1 CHIR=1 SPHI=0 EAVG=1 CMD=1 RCOR=0 XROT=2 AEPSI=0 JDIG=1 FORM=1 WAUTO=1 GAM=3.781558e-09 KAPPA=-4e-06 '
      'KAPR=-4e-06 H=0.0025 BETA=0 SOQ=1 SSD=1')
CH = {'H_F0': (HB, 'MS1=-0.5 MS2=0.5'), 'H_F1': (HB, 'MS1=0.5 MS2=0.5'), 'Ps_o': (PB, 'MS1=0.5 MS2=0.5'), 'Ps_p': (PB, 'MS1=0.5 MS2=-0.5')}
jobs = [(f'L95_{c}', b, ms, 0.95, 300000) for c, (b, ms) in CH.items()]
jobs += [(f'G{round(n * 100)}_{c}', b, ms, n, 50000) for n in (0.80, 0.90, 1.40, 1.50, 1.55, 1.60) for c, (b, ms) in CH.items()]
for name, b, ms, n, te in jobs: print(f'{name} {b} {ms} N0={n:.2f} E0=0 TEND={te}')
