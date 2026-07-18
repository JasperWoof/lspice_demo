* Stress 03b: NMOS cascode close to dropout, with explicit MID leak
* Expected: RLEAKM gives MID a clear DC/small-signal anchor, so plain NR is
* much easier than the no-leak version.
VDD vdd 0 1.2
VG1 g1 0 0.62
VG2 g2 0 0.95
RLOAD vdd out 8k
M1 mid g1 0 0 NM W=20u L=1u
M2 out g2 mid 0 NM W=20u L=1u
RLEAKM mid 0 100meg
.MODEL NM NMOS KP=200u VTO=0.5 LAMBDA=0.005 GAMMA=0.2 PHI=0.7 IS=1e-14 GMIN=1e-14
.END
