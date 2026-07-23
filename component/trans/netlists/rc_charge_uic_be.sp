* RC charge from capacitor initial voltage while the supply node still comes from OP.
V1 vdd 0 1
R1 vdd out 1k
C1 out 0 1u IC=0
.TRAN 100u 1m UIC
.END
