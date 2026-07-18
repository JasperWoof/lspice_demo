* Stress 02: reverse breakdown knee
* Expected: sharp derivative change around BV; can stress NR and damping.
V1 vdd 0 20
R1 vdd out 2k
DZ 0 out DZMOD
.MODEL DZMOD D IS=1e-14 N=1 BV=5 GMIN=1e-14
.END
