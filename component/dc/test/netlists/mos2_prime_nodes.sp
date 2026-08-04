* MOS2: RD/RS should create @M1:DPRIME and @M1:SPRIME in the DC index.
VDD vdd 0 3
VG gate 0 2
RLOAD vdd out 10k
M1 out gate 0 0 NM2 W=10u L=1u
.MODEL NM2 NMOS LEVEL=2 KP=100u VTO=0.7 LAMBDA=0.02 RD=100 RS=50
.END
