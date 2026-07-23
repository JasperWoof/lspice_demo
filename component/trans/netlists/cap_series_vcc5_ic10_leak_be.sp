* Same as cap_series_vcc5_ic10_be.sp, with a huge leak resistor to define DC OP.
V1 vdd 0 5
C1 vdd mid 1u IC=10
C2 mid 0 1u
Rleak mid 0 1t
.TRAN 100u 1m UIC
.END
