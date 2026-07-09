* CCCS current-control test.
* V1 forces 10V across R1, so I(VSENSE)=10mA.
* F1 outputs 2*I(VSENSE)=20mA from OUT to 0.
* With RLOAD=1k, expected V(OUT)=-20V.
V1 in 0 10
VSENSE in x 0
R1 x 0 1k
F1 out 0 VSENSE 2
RLOAD out 0 1k
.END
