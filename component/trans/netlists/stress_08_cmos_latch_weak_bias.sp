* Stress 08: cross-coupled CMOS latch with tiny asymmetry
* Expected: same multistable structure as stress_07, but a weak bias nudges
* the path toward Q high / QB low.
VDD vdd 0 1.8
VBIAS bias 0 1.8
RSEED bias q 500meg
MP1 q qb vdd vdd PM W=8u L=1u
MN1 q qb 0 0 NM W=4u L=1u
MP2 qb q vdd vdd PM W=8u L=1u
MN2 qb q 0 0 NM W=4u L=1u
RQ q 0 1gig
RQB qb 0 1gig
.MODEL NM NMOS KP=200u VTO=0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.MODEL PM PMOS KP=100u VTO=-0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.END
