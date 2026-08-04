* Asynchronous CMOS SR latch timing example.
* RST pulls Q low; a later SET pulse pulls QB low and makes Q high.
VDD vdd 0 1.8
VRST rst 0 PULSE(0 1.8 20p 5p 5p 60p)
VSET set 0 PULSE(0 1.8 150p 5p 5p 60p)
MP1 q qb vdd vdd PM W=8u L=1u
MN1 q qb 0 0 NM W=4u L=1u
MP2 qb q vdd vdd PM W=8u L=1u
MN2 qb q 0 0 NM W=4u L=1u
MN_RST q rst 0 0 NM W=20u L=1u
MN_SET qb set 0 0 NM W=20u L=1u
CQ q 0 20f
CQB qb 0 20f
RQ q 0 1gig
RQB qb 0 1gig
.MODEL NM NMOS KP=200u VTO=0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.MODEL PM PMOS KP=100u VTO=-0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.TRAN 1p 300p UIC
.IC V(q)=1.8 V(qb)=0
.PROBE V(rst) V(set) V(q) V(qb)
.END
