* VCCS gm test.
* VCTRL=2V, gm=1m, RLOAD=1k.
* Current source direction is out -> 0, so expected V(OUT)=-2V.
V1 ctrl 0 2
G1 out 0 ctrl 0 1m
RLOAD out 0 1k
.END
