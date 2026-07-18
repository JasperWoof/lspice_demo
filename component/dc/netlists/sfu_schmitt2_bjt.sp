* SFU homotopy reference: Schmitt Trigger Circuit 2
* Modified nodal equation mapping:
*   x1=E, x2=C1, x3=C2, x4=B2, x5=B1, x6=VCC
*   x7=I(VCC)

RE  E   0    100
R1  C1  B2   10k
R2  B1  VCC  5k
R3  B1  0    1250
R4  B2  0    1meg
RC1 C1  VCC  1500
RC2 C2  VCC  1k

VCC VCC 0    10

Q1 C1 B1 E QSFU
Q2 C2 B2 E QSFU

.MODEL QSFU NPN IS=1e-16 AF=0.99 AR=0.5 N=38.78
.END
