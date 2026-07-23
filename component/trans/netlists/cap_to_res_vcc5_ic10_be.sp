* VDD -- C(IC=10V) -- OUT -- R -- GND.
V1 vdd 0 5
C1 vdd out 1u IC=10
R1 out 0 1k
.TRAN 100u 1m UIC
.END
