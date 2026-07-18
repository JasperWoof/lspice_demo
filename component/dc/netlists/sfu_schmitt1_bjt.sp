* SFU homotopy reference: Schmitt Trigger Circuit 1
* Modified nodal equation mapping:
*   x1=C1, x2=E, x3=C2, x4=B2, x5=B1/VIN, x6=VCC
*   x7=I(VCC), x8=I(VIN)

R3  C1  B2   10k
RC1 C1  VCC  2k
RC2 C2  VCC  1k
RE  E   0    100

VIN B1  0    1.5
VCC VCC 0    10

Q1 C1 B1 E QSFU
Q2 C2 B2 E QSFU

.MODEL QSFU NPN IS=1e-16 AF=0.99 AR=0.5 N=38.78
.END
