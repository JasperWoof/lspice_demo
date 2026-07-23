* Same physical initial state as C1 IC=10, written as node-level .IC.
V1 vdd 0 5
C1 vdd out 1u
R1 out 0 1k
.IC V(out)=-5
.TRAN 100u 1m UIC
.END
