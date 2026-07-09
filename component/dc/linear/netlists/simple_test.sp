* Simple parser test netlist
V1 vdd 0 5
I1 in 0 1m ; current source from in to ground
R1 vdd in 10k
C1 in 0 1u
L1 in out 2m

* Nonlinear devices
D1 out 0 dmod
Q1 out in 0 npnmod
M1 drain gate source bulk nmos W=10u L=1u
+ AD=2p AS=2p

* Voltage-controlled sources
E1 eout 0 in 0 2
G1 gout 0 in 0 1m

* Current-controlled sources use current through a voltage source
Vsense out sense 0
F1 fout 0 Vsense 10
H1 hout 0 Vsense 1k

.model dmod D IS=1e-14
.model npnmod NPN BF=100
.model nmos NMOS VTO=0.7 KP=100u
.END
