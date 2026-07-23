* Without UIC, C/L IC= is ignored by this first transient implementation.
V1 vdd 0 1
R1 vdd out 1k
C1 out 0 1u IC=0
.TRAN 100u 1m
.END
