* Driven series-RLC network: source edge, series loss, inductor, capacitor,
* load, and both voltage/current probes.
VSTEP in 0 PULSE(0 1 0 2u 2u 2m 4m)
RS in l_in 10
L1 l_in out 10m IC=0
C1 out 0 1u IC=0
RLOAD out 0 1k
.TRAN 2u 8m UIC
.PROBE V(in) V(l_in) V(out) I(L1)
.END
