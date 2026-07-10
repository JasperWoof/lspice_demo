* Symmetric NMOS differential pair DC operating point
VDD vdd 0 2.5
VINP inp 0 1.2
VINN inn 0 1.2
RD1 vdd d1 10k
RD2 vdd d2 10k
M1 d1 inp tail 0 NM W=10u L=1u
M2 d2 inn tail 0 NM W=10u L=1u
ITAIL tail 0 200u
.MODEL NM NMOS KP=200u VTO=0.5 LAMBDA=0.02 GAMMA=0 PHI=0.7 IS=1e-14
.END
