* Numeric-node .IC syntax, PSpice-style.
V1 1 0 5
C1 1 2 1u
R1 2 0 1k
.IC V(2)=-5
.TRAN 100u 1m UIC
.END
