* SFU homotopy reference: Chua Circuit, modified nodal equations
* Node mapping follows the MATLAB variables X(1)..X(14):
*   X1=N1, X2=N2, ..., X14=N14
* Voltage-source branch currents:
*   X15=I(VCC1), X16=I(VCC2), X17=I(V1), X18=I(V2)
*
* SFU BJT parameters:
*   IS=1e-9, BF=100, BR=1, N=38.7766
* Current model conversion:
*   AF = BF/(BF+1) = 0.9900990099009901
*   AR = BR/(BR+1) = 0.5

V1   N1  N2  10
V2   N11 N3  2
VCC1 N13 0   12
VCC2 N14 0   12

R1   N2  N3   10k
R2   N4  N13  4k
R3   N5  N14  4k
R4   N1  0    5k
R5   N4  N6   30k
R6   N8  0    500
R7   N9  0    500
R8   N5  N7   30k
R9   N6  0    10100
R10  N7  0    10100
R11  N10 N13  4k
R12  N12 N14  4k
R13  N3  N10  30k
R14  N11 N12  30k

Q1 N4  N1 N8  QCHUA
Q2 N10 N6 N8  QCHUA
Q3 N5  N1 N9  QCHUA
Q4 N12 N7 N9  QCHUA

.MODEL QCHUA NPN IS=1e-9 AF=0.9900990099009901 AR=0.5 N=38.7766
.END
