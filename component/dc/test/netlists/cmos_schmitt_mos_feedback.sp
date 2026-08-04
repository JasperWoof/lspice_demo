* CMOS Schmitt trigger with MOS regenerative feedback
*
* Topology:
*   IN drives the first inverter, whose output is X.
*   X drives a second inverter, whose output is OUT.
*   OUT also drives two feedback devices connected to X:
*     MPFB pulls X up when OUT is low.
*     MNFB pulls X down when OUT is high.
*
* Around VIN ~= VDD/2, the feedback devices reinforce the current logic state.

VDD vdd 0 1.8
VIN in 0 0.9

* First inverter: X = inv(IN). This is the high-fanout internal node.
MP1 x in vdd vdd PM W=8u L=1u
MN1 x in 0   0   NM W=4u L=1u

* Second inverter: OUT = inv(X).
MP2 out x vdd vdd PM W=8u L=1u
MN2 out x 0   0   NM W=4u L=1u

* MOS feedback at the first inverter output node X.
MPFB x out vdd vdd PM W=24u L=1u
MNFB x out 0   0   NM W=12u L=1u

RXLEAK x   0 1gig
ROUTL  out 0 1gig

.MODEL NM NMOS KP=200u VTO=0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.MODEL PM PMOS KP=100u VTO=-0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.END
