# Audit 1325: 12 runs.  Stage A (dump): 2P of track 1116 to 2e5 a.u., fields written to $S/<ch>.bin.  Stage B: 1S to 3e5 a.u. -- J (LOADF: field and
# phases of the 2P run) and R (empty field), same grid (BOXF = BOX of the 2P run).  H: settings of 1157/1163 (local1159 line, U0 2e-7 Ha, WAUTO 1, SPHI 1,
# AEPSI 2); 2P3/2 = circle n 2, L 2; 1S = circle n 1, L 1 (1126, rule 1125: L - MS2 = l + 1/2, MS2 = +1/2 in both).  Ps: settings of 1214 (2P (2, 3/2),
# SOQ 1, SSD 1) and 1217 (1S Langer (1, 1/2), DARW DSEL HFC ANN SPS), KAPPA 4e-6.  Usage: jobs1325.py A|B SCRATCH
import sys
st, S = sys.argv[1], sys.argv[2]
HB = ('MODE=1 EFIX=1 CANON=1 DIAG=1 XRET=1 LL=1 SRET=1 SAVG=1 CLOCK=3 OMEGA=0 C=137 RR=0 GBAL=0 RCUT=0.05 RCLK=1 MAS=1 CHIP=1 EEV=1 PSTART=1 PHD=1 '
      'PCOR=1 FEM=1 CHIR=1 SPHI=1 EAVG=1 CMD=1 RCOR=0 XROT=2 AEPSI=2 JDIG=1 FORM=1 WAUTO=1 GAM=7.559e-9 KAPPA=-2e-07 KAPR=-2e-07 H=0.0025 BETA=0')
PB = ('MODE=1 M1=1.000000000 G1=2.00231930436 EFIX=1 CANON=1 DIAG=1 XRET=1 LL=1 SRET=1 SAVG=1 CLOCK=3 OMEGA=0 C=137 RR=0 GBAL=0 RCUT=0.05 RCLK=1 MAS=1 '
      'CHIP=1 EEV=1 PSTART=1 PHD=1 PCOR=1 FEM=1 CHIR=1 SPHI=0 EAVG=1 CMD=1 RCOR=0 XROT=2 AEPSI=0 JDIG=1 FORM=1 WAUTO=1 GAM=3.781558e-09 KAPPA=-4e-06 '
      'KAPR=-4e-06 H=0.0025 BETA=0')
CH = {'H_F0': (HB, 'MS1=-0.5 MS2=0.5', 'N0=2.0 E0=0', '', 'N0=1.0 E0=0', '', 8),
      'H_F1': (HB, 'MS1=0.5 MS2=0.5', 'N0=2.0 E0=0', '', 'N0=1.0 E0=0', '', 8),
      'Ps_o': (PB, 'MS1=0.5 MS2=0.5', 'N0=2.0 E0=0.661437827766', 'SOQ=1 SSD=1', 'N0=1.0 E0=0.866025403784', 'DARW=1 DSEL=1 HFC=1 ANN=1 SPS=1', 18),
      'Ps_p': (PB, 'MS1=0.5 MS2=-0.5', 'N0=2.0 E0=0.661437827766', 'SOQ=1 SSD=1', 'N0=1.0 E0=0.866025403784', 'DARW=1 DSEL=1 HFC=1 ANN=1 SPS=1', 18)}
for c, (b, ms, o2, x2, o1, x1, box) in CH.items():
    if st == 'A': print(f'A_{c} {b} {ms} {o2} {x2} TEND=200000 DUMPF={S}/{c}.bin'.replace('  ', ' '))
    else:
        print(f'J_{c} {b} {ms} {o1} {x1} BOXF={box} TEND=300000 LOADF={S}/{c}.bin'.replace('  ', ' '))
        print(f'R_{c} {b} {ms} {o1} {x1} BOXF={box} TEND=300000'.replace('  ', ' '))
