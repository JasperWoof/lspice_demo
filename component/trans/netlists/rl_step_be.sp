* RL step response with inductor initial current.
V1 in 0 PULSE(0 1 0 1u 1u 5m 10m)
R1 in out 1k
L1 out 0 1 IC=0
.TRAN 100u 5m UIC
.END
