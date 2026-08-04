* Same SRAM write transient as sram_6t_write.sp, with MOS2 and prime nodes.
VDD vdd 0 1.8
VWL wl 0 PULSE(0 1.8 50p 5p 5p 1n)
VBL bl 0 0
VBLB blb 0 1.8
MP1 q qb vdd vdd PM W=8u L=1u
MN1 q qb 0 0 NM W=4u L=1u
MP2 qb q vdd vdd PM W=8u L=1u
MN2 qb q 0 0 NM W=4u L=1u
MAX1 q wl bl 0 NM W=20u L=1u
MAX2 qb wl blb 0 NM W=20u L=1u
CQ q 0 20f
CQB qb 0 20f
RQ q 0 1gig
RQB qb 0 1gig
.MODEL NM NMOS LEVEL=2 KP=200u VTO=0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14 TOX=20n CGSO=0.2n CGDO=0.2n CGBO=0.05n CJ=0.2m CJSW=0.1n PB=0.8 MJ=0.5 MJSW=0.33 RD=20 RS=10
.MODEL PM PMOS LEVEL=2 KP=100u VTO=-0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14 TOX=20n CGSO=0.2n CGDO=0.2n CGBO=0.05n CJ=0.2m CJSW=0.1n PB=0.8 MJ=0.5 MJSW=0.33 RD=20 RS=10
.TRAN 1p 400p UIC
.IC V(q)=1.8 V(qb)=0
.PROBE V(wl) V(bl) V(blb) V(q) V(qb)
.END
