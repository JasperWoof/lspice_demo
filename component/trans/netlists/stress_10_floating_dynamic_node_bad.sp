* Stress 10: intentionally bad DC topology
* Expected: this should fail as a structural problem. In DC, the capacitor is
* open, so FLOAT has no real DC path. Homotopy should not be expected to fix it.
V1 in 0 1
C1 in float 1p
.END
