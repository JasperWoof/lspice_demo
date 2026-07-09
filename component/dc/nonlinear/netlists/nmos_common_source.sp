* NMOS common-source amplifier DC operating point
VDD vdd 0 2.5
VG gate 0 0.9
RD vdd out 10k
M1 out gate 0 0 NM W=10u L=1u
.MODEL NM NMOS KP=200u VTO=0.5 LAMBDA=0.02 GAMMA=0 PHI=0.7 IS=1e-14
.END
