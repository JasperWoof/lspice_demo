* Stress 11: 3-stage CMOS ring oscillator, DC operating point
* Expected: in transient this circuit oscillates. In DC analysis, the solver
* searches for the unstable/metastable operating point of the odd inverter loop.
VDD vdd 0 1.8
MP1 n1 n3 vdd vdd PM W=8u L=1u
MN1 n1 n3 0 0 NM W=4u L=1u
MP2 n2 n1 vdd vdd PM W=8u L=1u
MN2 n2 n1 0 0 NM W=4u L=1u
MP3 n3 n2 vdd vdd PM W=8u L=1u
MN3 n3 n2 0 0 NM W=4u L=1u
C1 n1 0 20f
C2 n2 0 20f
C3 n3 0 20f
RLEAK1 n1 0 1gig
RLEAK2 n2 0 1gig
RLEAK3 n3 0 1gig
.MODEL NM NMOS KP=200u VTO=0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.MODEL PM PMOS KP=100u VTO=-0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.END
