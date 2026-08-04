* MOS2 transient smoke test, including the D'/S' internal-node path.
VDD vdd 0 3
VG gate 0 PULSE(0 2 0 1n 1n 4n 10n)
RLOAD vdd out 10k
M1 out gate 0 0 NM2 W=10u L=1u
CLOAD out 0 1p
.MODEL NM2 NMOS LEVEL=2 KP=100u VTO=0.7 LAMBDA=0.02 RD=100 RS=50 CGSO=1p CGDO=1p
.TRAN 1n 20n UIC
.PROBE V(OUT) V(@M1:DPRIME) V(GATE)
.END
