* RC discharge with capacitor initial condition.
* BE exact recurrence: v[n+1] = (C/h) / (1/R + C/h) * v[n].
R1 out 0 1k
C1 out 0 1u IC=1
.TRAN 100u 5m UIC
.END
