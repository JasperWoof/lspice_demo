* Stress 09: 6T SRAM hold state
* Expected: common multistable memory cell. Access devices are off, but their
* junctions add extra weak nonlinear structure.
VDD vdd 0 1.8
VWL wl 0 0
VBL bl 0 1.8
VBLB blb 0 1.8
MP1 q qb vdd vdd PM W=8u L=1u
MN1 q qb 0 0 NM W=4u L=1u
MP2 qb q vdd vdd PM W=8u L=1u
MN2 qb q 0 0 NM W=4u L=1u
MAX1 q wl bl 0 NM W=3u L=1u
MAX2 qb wl blb 0 NM W=3u L=1u
RQ q 0 1gig
RQB qb 0 1gig
.MODEL NM NMOS KP=200u VTO=0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.MODEL PM PMOS KP=100u VTO=-0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.END
