* Stress 07b: cross-coupled CMOS latch with asymmetric leakage anchors
* This is stress_07 with a tiny symmetry break:
*   RQ  = 1gig
*   RQB = 1tera
*
* The asymmetry nudges homotopy away from the exact Q=QB subspace, making it
* easier to reach a stable latch branch instead of only the metastable point.
VDD vdd 0 1.8
MP1 q qb vdd vdd PM W=8u L=1u
MN1 q qb 0 0 NM W=4u L=1u
MP2 qb q vdd vdd PM W=8u L=1u
MN2 qb q 0 0 NM W=4u L=1u
RQ q 0 1gig
RQB qb 0 1tera
.MODEL NM NMOS KP=200u VTO=0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.MODEL PM PMOS KP=100u VTO=-0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.END
