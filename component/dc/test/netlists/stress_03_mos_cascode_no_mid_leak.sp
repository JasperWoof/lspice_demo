* Stress 03: NMOS cascode close to dropout, no explicit MID leak
* Expected: MID is no longer anchored by RLEAKM. It can still have a very weak
* DC path through MOS bulk junction IS/GMIN, so this tests how much the model's
* tiny junction conductances stabilize the first Newton matrix.
VDD vdd 0 1.2
VG1 g1 0 0.62
VG2 g2 0 0.95
RLOAD vdd out 8k
M1 mid g1 0 0 NM W=20u L=1u
M2 out g2 mid 0 NM W=20u L=1u
.MODEL NM NMOS KP=200u VTO=0.5 LAMBDA=0.005 GAMMA=0.2 PHI=0.7 IS=1e-14 GMIN=1e-14
.END
