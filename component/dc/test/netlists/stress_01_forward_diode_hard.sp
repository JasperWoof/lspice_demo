* Stress 01: hard forward-biased diode
* Expected: strong exponential nonlinearity; usually damping should help.
V1 vdd 0 30
R1 vdd out 5
D1 out 0 DHARD
.MODEL DHARD D IS=1e-14 N=1 GMIN=1e-14
.END
